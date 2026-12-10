# Counterfactual simulations with the pace split into own response time and
# waiting time
#
# How much of the gap in the number of samples between the group and the solo
# condition can the time spent waiting for the others account for, and how much
# the social stopping terms? As 12_lockstep_counterfactual.R, but for the group
# model in which the pace of the current trial is split into the participant's
# own response time and the waiting time (group_pace_split_ndec; see
# 08_lockstep.R). The real 33 groups, each playing its real sequence of
# problems, are simulated forward under five scenarios:
#
#   fitted             the model as fitted (posterior predictive check)
#   no_social          the social stopping terms are removed (social evidence
#                      strength, dec1-dec4, agreement)
#   no_wait_trial      no waiting within the current trial (pace_wait at 0 s
#                      per sample); pace_past as in the lockstep procedure
#   no_wait            no waiting at all: in addition, pace_past is each
#                      member's own pace, as in the solo condition
#   no_social_no_wait  no_social and no_wait together
#
# Time is generated within the simulation (see simulate_group_full()). Each
# member's response times are the observed ones for the steps the member
# actually played and are drawn from the member's response times in all trials
# (from the second sample on) for later steps. A step lasts until the slowest
# member who is still sampling has responded, plus a lag drawn from the
# observed lags between the last key press and the feedback; the others wait
# for the difference.
#
# The no-waiting scenarios extrapolate, but less than the solo-pace scenarios
# of 12_lockstep_counterfactual.R: no waiting is about 2 SD below the mean of
# pace_wait, just outside the observed range. They treat the coefficient of
# pace_wait as the causal effect of waiting. With pace_past the extrapolation
# is larger (the own pace is far below the paces of the group condition), which
# is why no_wait_trial is reported separately. The members still move in
# lockstep in every scenario, so peers' choices are revealed at the same steps.
#
# Output: output/sim/lockstep_counterfactual_split.rds; a summary is printed.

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
stopifnot(all(c("pace_own", "pace_wait") %in% names(extra_scales)))

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)


# Subject-level posterior draws ----------------------------------------------

base_params <- c(
  "beta_intercept", "beta_step", "beta_trial", "beta_outcome", "beta_extremity",
  "beta_both_seen", "beta_strength", "beta_social_strength",
  "beta_social_intercept", "beta_confirm", "gamma_intercept", "gamma_value",
  "gamma_estim", "gamma_discover", "gamma_switch", "gamma_social", "tau_mean",
  "eta_intercept", "eta_strength", "eta_social_strength", "theta"
)
# Order of the extra covariates of group_pace_split_ndec (`variants` in
# 08_lockstep.R)
extra_params <- c("beta_pace_own", "beta_pace_wait", "beta_pace_past",
  "beta_dec2", "beta_dec3", "beta_dec4")
social_stop_params <- c("beta_social_strength", "beta_social_intercept",
  "beta_confirm", "beta_dec2", "beta_dec3", "beta_dec4")

# n_draws random draws, as a list (one per draw) of subject x parameter
# matrices. Cached; delete the file after refitting.
draws_path <- here("output/fit/subj_draws_group_pace_split_ndec.rds")
if (file.exists(draws_path)) {
  subj_draws <- readRDS(draws_path)
} else {
  fit <- readRDS(here("output/fit/fit_group_pace_split_ndec.rds"))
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


# Design: the real groups and their sequences of problems ---------------------

df_group <- df_trials |> filter(condition == "group")

# Subject index of the Stan models
subj_map <- df_group |>
  distinct(group_id, subject_id) |>
  mutate(subj = as.numeric(as.factor(subject_id)))
stopifnot(nrow(subj_map) == nrow(subj_draws[[1]]))
members_by_group <- split(subj_map$subj, subj_map$group_id)

opts <- df_options |>
  filter(trial_type != "attention_check") |>
  select(option_id, v_a_high, v_a_low, v_b_high, v_b_low, p_a_high, p_b_high)
stopifnot(!anyDuplicated(opts$option_id))

# trial_num is z-scored over the trials of the condition, as in 02_stan_data.R
design <- df_group |>
  mutate(trial_num = scale(trial_number)[, 1]) |>
  distinct(group_id, trial_number, trial_num, option_id) |>
  arrange(group_id, trial_number) |>
  left_join(opts, by = "option_id")
stopifnot(nrow(design) == n_distinct(df_group$group_id) * 36, !anyNA(design))
design_by_group <- split(design, design$group_id)


# Response times and feedback lags --------------------------------------------

# Every sample: own response time (from the previous feedback to the own key
# press) and waiting time (from the own key press to the feedback), in s
df_steps <- df_group |>
  transmute(
    group_id, subject_id, trial_number, n = n_samples_self,
    press    = map(rt_sampling, parse_list_string),
    feedback = map2(feedback_time_samples, press,
      \(x, p) parse_list_string(x)[seq_along(p)])
  ) |>
  unnest(c(press, feedback)) |>
  group_by(subject_id, trial_number) |>
  mutate(
    step   = row_number(),
    own_rt = pmax(press - lag(feedback, default = 0), 1) / 1000,
    wait   = (feedback - press) / 1000
  ) |>
  ungroup() |>
  left_join(subj_map, by = c("group_id", "subject_id"))

# Observed response times of every member in every trial (NA after the member
# stopped), as a list of group_size x max_samples matrices per group
own_rt_observed <- map(members_by_group, \(subjs) {
  d <- df_steps |> filter(subj %in% subjs)
  map(split(d, d$trial_number), \(dt) {
    m <- matrix(NA_real_, length(subjs), max_samples)
    m[cbind(match(dt$subj, subjs), dt$step)] <- dt$own_rt
    m
  })
})
# Each member's response times from the second sample on, over all trials
own_rt_pool <- df_steps |> filter(step >= 2) |> (\(d) split(d$own_rt, d$subj))()
stopifnot(length(own_rt_pool) == nrow(subj_map))

# Lag between the last key press and the feedback, by the number of members
# who are making their consequential choice during the step (those who stopped
# at the preceding step)
choosing <- df_group |>
  count(group_id, trial_number, step = n_samples_self + 1L, name = "n_choosing")
feedback_lag <- df_steps |>
  group_by(group_id, trial_number, step) |>
  summarise(lag = pmax(mean(feedback) - max(press), 0) / 1000,
    .groups = "drop") |>
  left_join(choosing, by = c("group_id", "trial_number", "step")) |>
  mutate(n_choosing = pmin(replace_na(n_choosing, 0L), 3L)) |>
  (\(d) split(d$lag, d$n_choosing))()
stopifnot(identical(names(feedback_lag), as.character(0:3)))


# Simulation -----------------------------------------------------------------

scenarios <- tribble(
  ~scenario,            ~social, ~waiting, ~past,
  "fitted",             TRUE,    TRUE,     "lockstep",
  "no_social",          FALSE,   TRUE,     "lockstep",
  "no_wait_trial",      TRUE,    FALSE,    "lockstep",
  "no_wait",            TRUE,    FALSE,    "own",
  "no_social_no_wait",  FALSE,   FALSE,    "own"
)

# One group playing its sequence of problems with one posterior draw
simulate_group <- function(g, params, social, waiting, past) {
  subjs <- members_by_group[[g]]
  pars  <- params[subjs, , drop = FALSE]
  if (!social) pars[, social_stop_params] <- 0
  des   <- design_by_group[[g]]

  # Pace of each simulated trial (s per sample): one column per member
  trial_pace <- matrix(NA_real_, nrow(des), length(subjs))
  out <- vector("list", nrow(des))
  for (j in seq_len(nrow(des))) {
    # Observed response times, completed with draws from each member's pool
    own_rt <- own_rt_observed[[g]][[as.character(des$trial_number[j])]]
    for (i in seq_along(subjs)) {
      missing <- which(is.na(own_rt[i, ]))
      pool    <- own_rt_pool[[as.character(subjs[i])]]
      own_rt[i, missing] <- pool[sample.int(length(pool), length(missing),
        replace = TRUE)]
    }
    # Standardized pace of the preceding trials; 0 (the mean) in the first one
    pace_past <- if (j == 1) rep(0, length(subjs)) else
      (log(colMeans(trial_pace[seq_len(j - 1), , drop = FALSE])) -
        extra_scales$pace_past[["center"]]) / extra_scales$pace_past[["scale"]]
    sim <- do.call(simulate_group_full, c(
      list(group_size = length(subjs), n_trials = 1L, max_samples = max_samples,
        subject_id = subjs,
        own_rt = own_rt, feedback_lag = feedback_lag, waiting = waiting,
        pace_own_scale = extra_scales$pace_own,
        pace_wait_scale = extra_scales$pace_wait,
        pace_past = pace_past,
        beta_scale = group_scales$beta_scale,
        social_scale = group_scales$social_scale,
        t_offset = group_scales$t_offset, k = group_scales$k,
        outcome_mean = group_scales$outcome_mean,
        outcome_sd = group_scales$outcome_sd,
        trial_num = des$trial_num[j],
        v_A_high = des$v_a_high[j], v_A_low = des$v_a_low[j],
        v_B_high = des$v_b_high[j], v_B_low = des$v_b_low[j],
        p_A_high = des$p_a_high[j], p_B_high = des$p_b_high[j]),
      as.data.frame(pars)
    ))
    # Pace of the trial. Lockstep: time until the last member's last sample,
    # divided by the number of steps (shared by the members, as pace_past in
    # 08_lockstep.R). Own: each member's own time per sample, as in the solo
    # condition.
    trial_pace[j, ] <- if (past == "lockstep") {
      max(sim$elapsed) / max(sim$n_samples)
    } else {
      sim$own_time / sim$n_samples
    }
    out[[j]] <- tibble(group_id = g, subj = subjs,
      trial_number = des$trial_number[j], n_samples = sim$n_samples,
      own_time = sim$own_time, elapsed = sim$elapsed)
  }
  bind_rows(out)
}

sim_path <- here("output/sim/lockstep_counterfactual_split.rds")
if (file.exists(sim_path)) {
  sims <- readRDS(sim_path)
} else {
  sims <- mclapply(seq_len(n_draws), \(r) {
    pmap_dfr(scenarios, \(scenario, social, waiting, past) {
      map_dfr(names(members_by_group),
        \(g) simulate_group(g, subj_draws[[r]], social, waiting, past)) |>
        mutate(scenario = scenario, rep = r)
    })
  }, mc.cores = workers, mc.set.seed = TRUE)
  stopifnot(!map_lgl(sims, inherits, "try-error"))
  sims <- bind_rows(sims)
  saveRDS(sims, sim_path)
}


# Summary --------------------------------------------------------------------

interval <- function(x) sprintf("%.2f [%.2f, %.2f]",
  mean(x), quantile(x, 0.025), quantile(x, 0.975))

observed <- df_trials |>
  group_by(condition) |>
  summarise(n = mean(n_samples_self))
obs_group <- observed$n[observed$condition == "group"]
obs_solo  <- observed$n[observed$condition == "solo"]
obs_first <- df_group |>
  group_by(group_id, option_id) |>
  summarise(first_n = min(n_samples_self), .groups = "drop") |>
  summarise(mean(first_n)) |>
  pull()
# Own and waiting time per sample at the last sample of each trial
obs_time <- df_steps |>
  group_by(subject_id, trial_number) |>
  summarise(own = sum(own_rt) / n(), wait = sum(wait) / n(), .groups = "drop") |>
  summarise(own = mean(own), wait = mean(wait))

# Per replicate: mean number of samples, mean of the first decider of each
# group trial, and mean own and lockstep waiting time per sample (the waiting
# time is the one implied by the lockstep procedure, also in the no-waiting
# scenarios, where it does not enter the model)
by_rep <- sims |>
  mutate(own = own_time / n_samples, wait = (elapsed - own_time) / n_samples) |>
  group_by(scenario, rep, group_id, trial_number) |>
  summarise(first_n = min(n_samples), k = n(), n = mean(n_samples),
    own = mean(own), wait = mean(wait), .groups = "drop") |>
  group_by(scenario, rep) |>
  summarise(across(c(n, own, wait), \(x) weighted.mean(x, k)),
    first_n = mean(first_n), .groups = "drop") |>
  mutate(scenario = factor(scenario, levels = scenarios$scenario))

cat("\nObserved mean number of samples: group", round(obs_group, 2),
  " solo", round(obs_solo, 2),
  "\nObserved first decider (group):", round(obs_first, 2),
  "\nObserved s per sample (group): own", round(obs_time$own, 2),
  " waiting", round(obs_time$wait, 2), "\n")
cat("\nPredicted (mean and 95% interval over", n_draws, "posterior draws)\n")
print(
  by_rep |>
    group_by(scenario) |>
    summarise(n_samples = interval(n), first_decider = interval(first_n),
      own_s = interval(own), lockstep_wait_s = interval(wait),
      # Share of the observed gap between the conditions that is closed
      gap_closed = interval((n - obs_group) / (obs_solo - obs_group))),
  width = 200
)

# Differences from the fitted scenario within replicate
cat("\nChange in the mean number of samples from the fitted scenario\n")
print(
  by_rep |>
    select(scenario, rep, n) |>
    pivot_wider(names_from = scenario, values_from = n) |>
    transmute(across(-c(rep, fitted), \(x) x - fitted)) |>
    summarise(across(everything(), interval)),
  width = 200
)

# Posterior predictive check of the fitted scenario: distribution of the
# participants' mean number of samples
qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
cat("\nQuantiles of the participants' mean number of samples\n")
print(rbind(
  observed = quantile(
    df_group |> group_by(subject_id) |> summarise(n = mean(n_samples_self)) |>
      pull(n), qs),
  fitted = sims |>
    filter(scenario == "fitted") |>
    group_by(rep, subj) |>
    summarise(n = mean(n_samples), .groups = "drop_last") |>
    summarise(q = list(quantile(n, qs)), .groups = "drop") |>
    pull(q) |>
    do.call(what = rbind) |>
    colMeans()
) |> round(2))
