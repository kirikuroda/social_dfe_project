# Number of samples predicted by the solo model with the participant's own pace
#
# The counterfactual scenarios of 13_lockstep_counterfactual_split.R are
# compared with the observed mean of the solo condition. Here the solo model
# (solo_pace_own; see 08_lockstep.R) is simulated forward in the same way, so
# that they can also be compared with what the solo model itself predicts.
#
# The 164 solo participants each play their real sequence of 36 problems, with
# 200 posterior draws of the participant-level parameters. Time is generated as
# in 13_lockstep_counterfactual_split.R: the response times are the observed
# ones for the samples the participant actually drew and are drawn from the
# participant's response times in all trials (from the second sample on) for
# later samples. There is no waiting; a sample lasts for the response time plus
# a lag drawn from the observed lags between the key press and the feedback of
# the solo condition. pace_past is the pace of the preceding simulated trials
# (time until the feedback for the last sample, divided by the number of
# samples), as in 08_lockstep.R.
#
# Output: output/sim/lockstep_solo_predictive.rds; a summary is printed.

library(tidyverse)
library(here)
library(posterior)
library(parallel)
source(here("function/R/utils.R"))      # parse_list_string()
source(here("function/R/simulate.R"))
load(here("data/data.rda"))

n_draws <- 200L
workers <- 40L
seed    <- 1
max_samples <- 40L

group_scales <- readRDS(here("output/fit/group_scales.rds"))
extra_scales <- readRDS(here("output/fit/lockstep_scales.rds"))
stopifnot(all(c("pace_own_solo", "pace_past_solo") %in% names(extra_scales)))

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)


# Subject-level posterior draws ----------------------------------------------

base_params <- c(
  "beta_intercept", "beta_step", "beta_trial", "beta_outcome", "beta_extremity",
  "beta_both_seen", "beta_strength", "gamma_intercept", "gamma_value",
  "gamma_estim", "gamma_discover", "gamma_switch", "tau_mean"
)
# Order of the extra covariates of solo_pace_own (`variants` in 08_lockstep.R)
extra_params <- c("beta_pace_own", "beta_pace_past")

# n_draws random draws, as a list (one per draw) of subject x parameter
# matrices. Cached; delete the file after refitting.
draws_path <- here("output/fit/subj_draws_solo_pace_own.rds")
if (file.exists(draws_path)) {
  subj_draws <- readRDS(draws_path)
} else {
  fit <- readRDS(here("output/fit/fit_solo_pace_own.rds"))
  m <- as_draws_matrix(fit$draws(c(base_params, "beta_extra")))
  rm(fit)
  m <- unclass(m[sample(nrow(m), n_draws), ])
  n_subj <- sum(str_starts(colnames(m), "beta_intercept\\["))
  stopifnot(sum(str_starts(colnames(m), "beta_extra\\[")) ==
    length(extra_params) * n_subj)
  subj_draws <- map(seq_len(nrow(m)), \(i) {
    out <- cbind(
      sapply(base_params, \(p) m[i, paste0(p, "[", seq_len(n_subj), "]")]),
      sapply(seq_along(extra_params),
        \(k) m[i, paste0("beta_extra[", k, ",", seq_len(n_subj), "]")])
    )
    dimnames(out) <- list(NULL, c(base_params, extra_params))
    out
  })
  saveRDS(subj_draws, draws_path)
}
stopifnot(length(subj_draws) >= n_draws)


# Design: the solo participants and their sequences of problems ---------------

df_solo <- df_trials |> filter(condition == "solo")

# Subject index of the Stan models
subj_map <- df_solo |>
  distinct(subject_id) |>
  mutate(subj = as.numeric(as.factor(subject_id)))
stopifnot(nrow(subj_map) == nrow(subj_draws[[1]]))

opts <- df_options |>
  filter(trial_type != "attention_check") |>
  select(option_id, v_a_high, v_a_low, v_b_high, v_b_low, p_a_high, p_b_high)

# trial_num is z-scored over the trials of the condition, as in 02_stan_data.R
design <- df_solo |>
  mutate(trial_num = scale(trial_number)[, 1]) |>
  left_join(subj_map, by = "subject_id") |>
  select(subj, trial_number, trial_num, option_id) |>
  arrange(subj, trial_number) |>
  left_join(opts, by = "option_id")
stopifnot(nrow(design) == nrow(subj_map) * 36, !anyNA(design))
design_by_subj <- split(design, design$subj)


# Response times and feedback lags --------------------------------------------

# Every sample: own response time (from the previous feedback to the own key
# press) and the lag from the key press to the feedback, in s
df_steps <- df_solo |>
  transmute(
    subject_id, trial_number,
    press    = map(rt_sampling, parse_list_string),
    feedback = map2(feedback_time_samples, press,
      \(x, p) parse_list_string(x)[seq_along(p)])
  ) |>
  unnest(c(press, feedback)) |>
  group_by(subject_id, trial_number) |>
  mutate(
    step   = row_number(),
    own_rt = pmax(press - lag(feedback, default = 0), 1) / 1000,
    lag    = pmax(feedback - press, 0) / 1000
  ) |>
  ungroup() |>
  left_join(subj_map, by = "subject_id")

# Observed response times of every participant in every trial (NA after the
# participant stopped), as a list of 1 x max_samples matrices per participant
own_rt_observed <- map(split(df_steps, df_steps$subj), \(d) {
  map(split(d, d$trial_number), \(dt) {
    m <- matrix(NA_real_, 1L, max_samples)
    m[1, dt$step] <- dt$own_rt
    m
  })
})
# Each participant's response times from the second sample on, over all trials
own_rt_pool <- df_steps |> filter(step >= 2) |> (\(d) split(d$own_rt, d$subj))()
stopifnot(length(own_rt_pool) == nrow(subj_map))

# simulate_group_full() takes one vector of lags per number of members who are
# making their consequential choice; with one member only the first is used
feedback_lag <- rep(list(df_steps$lag), 4)


# Simulation -----------------------------------------------------------------

# One participant playing their sequence of problems with one posterior draw.
# simulate_group_full() with a single member and no social terms is the solo
# model.
simulate_subject <- function(s, params) {
  pars <- params[as.integer(s), , drop = FALSE]
  des  <- design_by_subj[[s]]
  pool <- own_rt_pool[[s]]

  trial_pace <- rep(NA_real_, nrow(des))
  out <- vector("list", nrow(des))
  for (j in seq_len(nrow(des))) {
    # Observed response times, completed with draws from the participant's pool
    own_rt  <- own_rt_observed[[s]][[as.character(des$trial_number[j])]]
    missing <- which(is.na(own_rt[1, ]))
    own_rt[1, missing] <- pool[sample.int(length(pool), length(missing),
      replace = TRUE)]
    # Standardized pace of the preceding trials; 0 (the mean) in the first one
    pace_past <- if (j == 1) 0 else
      (log(mean(trial_pace[seq_len(j - 1)])) -
        extra_scales$pace_past_solo[["center"]]) /
        extra_scales$pace_past_solo[["scale"]]
    sim <- do.call(simulate_group_full, c(
      list(group_size = 1L, n_trials = 1L, max_samples = max_samples,
        subject_id = s,
        own_rt = own_rt, feedback_lag = feedback_lag, waiting = FALSE,
        pace_own_scale = extra_scales$pace_own_solo,
        pace_past = pace_past,
        beta_scale = group_scales$beta_scale,
        t_offset = group_scales$t_offset, k = group_scales$k,
        outcome_mean = group_scales$outcome_mean,
        outcome_sd = group_scales$outcome_sd,
        trial_num = des$trial_num[j],
        v_A_high = des$v_a_high[j], v_A_low = des$v_a_low[j],
        v_B_high = des$v_b_high[j], v_B_low = des$v_b_low[j],
        p_A_high = des$p_a_high[j], p_B_high = des$p_b_high[j]),
      as.data.frame(pars)
    ))
    trial_pace[j] <- sim$elapsed / sim$n_samples
    out[[j]] <- tibble(subj = as.integer(s),
      trial_number = des$trial_number[j], n_samples = sim$n_samples,
      own_time = sim$own_time, elapsed = sim$elapsed)
  }
  bind_rows(out)
}

sim_path <- here("output/sim/lockstep_solo_predictive.rds")
if (file.exists(sim_path)) {
  sims <- readRDS(sim_path)
} else {
  sims <- mclapply(seq_len(n_draws), \(r) {
    map_dfr(names(design_by_subj),
      \(s) simulate_subject(s, subj_draws[[r]])) |>
      mutate(rep = r)
  }, mc.cores = workers, mc.set.seed = TRUE)
  stopifnot(!map_lgl(sims, inherits, "try-error"))
  sims <- bind_rows(sims)
  saveRDS(sims, sim_path)
}


# Summary --------------------------------------------------------------------

interval <- function(x) sprintf("%.2f [%.2f, %.2f]",
  mean(x), quantile(x, 0.025), quantile(x, 0.975))

obs_solo <- mean(df_solo$n_samples_self)
obs_time <- df_steps |>
  group_by(subject_id, trial_number) |>
  summarise(own = sum(own_rt) / n(), .groups = "drop") |>
  summarise(own = mean(own)) |>
  pull()

by_rep <- sims |>
  group_by(rep) |>
  summarise(n = mean(n_samples), own = mean(own_time / n_samples))

cat("\nObserved (solo): mean number of samples", round(obs_solo, 2),
  " own s per sample", round(obs_time, 2), "\n")
cat("Predicted by solo_pace_own (mean and 95% interval over", n_draws,
  "posterior draws):\n  mean number of samples", interval(by_rep$n),
  "\n  own s per sample", interval(by_rep$own), "\n")

qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
cat("\nQuantiles of the participants' mean number of samples\n")
print(rbind(
  observed = quantile(
    df_solo |> group_by(subject_id) |> summarise(n = mean(n_samples_self)) |>
      pull(n), qs),
  predicted = sims |>
    group_by(rep, subj) |>
    summarise(n = mean(n_samples), .groups = "drop_last") |>
    summarise(q = list(quantile(n, qs)), .groups = "drop") |>
    pull(q) |>
    do.call(what = rbind) |>
    colMeans()
) |> round(2))

# Scenarios of the group model (13_lockstep_counterfactual_split.R) against the
# prediction of the solo model. The two sets of posterior draws are
# independent, so they are paired by replicate number.
cf_path <- here("output/sim/lockstep_counterfactual_split.rds")
if (file.exists(cf_path)) {
  cf <- readRDS(cf_path) |>
    group_by(scenario, rep) |>
    summarise(n = mean(n_samples), .groups = "drop") |>
    inner_join(by_rep |> select(rep, n_solo = n), by = "rep")
  cat("\nGroup model scenarios against the prediction of the solo model\n")
  print(
    cf |>
      mutate(scenario = fct_reorder(scenario, n)) |>
      group_by(scenario) |>
      summarise(n_samples = interval(n),
        minus_solo_predicted = interval(n - n_solo),
        minus_solo_observed = interval(n - obs_solo)),
    width = 200
  )
}
