# Counterfactual simulations for the lockstep robustness analysis
#
# How much of the gap in the number of samples between the group and the solo
# condition can the pace of the trials account for, and how much the social
# stopping terms? The group model with the two paces and the number of decided
# peers (group_pace_ndec; see 08_lockstep.R) is simulated forward for the real
# 33 groups, each playing its real sequence of problems, under four scenarios:
#
#   fitted          the model as fitted (posterior predictive check)
#   no_social       the social stopping terms are removed (social evidence
#                   strength, dec1-dec4, agreement); pace as observed
#   solo_pace       the trials run at the pace of the solo condition; social
#                   terms as fitted
#   no_social_solo_pace  both
#
# Time. The feedback is simultaneous within a group, so the time taken by each
# step is a property of the group trial. For the steps a group actually
# played, the observed durations are used; later steps take the mean duration
# of that step number over all groups, multiplied by the relative pace of the
# trial (the mean ratio of its observed durations to the step means). In the
# solo-pace scenarios every step takes the mean duration of that step number
# in the solo condition, multiplied by the same relative pace. pace_trial and
# pace_past are then computed from the simulated trials as in 08_lockstep.R.
#
# The solo-pace scenarios extrapolate: the pace coefficients were estimated
# from the variation within the group condition and are applied to a pace far
# outside it, as if they were causal effects of time. They show how much time
# could account for at most under that assumption.
#
# Output: output/sim/lockstep_counterfactual.rds; a summary is printed.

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
# Order of the extra covariates of group_pace_ndec (`variants` in 08_lockstep.R)
extra_params <- c("beta_pace_trial", "beta_pace_past",
  "beta_dec2", "beta_dec3", "beta_dec4")
social_stop_params <- c("beta_social_strength", "beta_social_intercept",
  "beta_confirm", "beta_dec2", "beta_dec3", "beta_dec4")

# n_draws random draws, as a list (one per draw) of subject x parameter
# matrices. Cached; delete the file after refitting.
draws_path <- here("output/fit/subj_draws_group_pace_ndec.rds")
if (file.exists(draws_path)) {
  subj_draws <- readRDS(draws_path)
} else {
  fit <- readRDS(here("output/fit/fit_group_pace_ndec.rds"))
  m <- as_draws_matrix(fit$draws(c(base_params, "beta_extra")))
  rm(fit)
  m <- unclass(m[sample(nrow(m), n_draws), ])
  n_subj <- sum(str_starts(colnames(m), "beta_intercept\\["))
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


# Time taken by each step -----------------------------------------------------

# Feedback onset of every sample (s from the start of the trial)
df_feedback <- df_trials |>
  transmute(
    subject_id, condition, group_id, trial_number,
    press    = map(rt_sampling, parse_list_string),
    feedback = map2(feedback_time_samples, press,
      \(x, p) parse_list_string(x)[seq_along(p)] / 1000)
  ) |>
  mutate(step = map(feedback, seq_along)) |>
  select(-press) |>
  unnest(c(step, feedback))

# Group trials: the feedback is (nearly) simultaneous, so the onsets are
# averaged over the members who are still sampling.
dur_group <- df_feedback |>
  filter(condition == "group") |>
  group_by(group_id, trial_number, step) |>
  summarise(feedback = mean(feedback), .groups = "drop_last") |>
  mutate(duration = diff(c(0, feedback))) |>
  ungroup()
dur_solo <- df_feedback |>
  filter(condition == "solo") |>
  group_by(subject_id, trial_number) |>
  mutate(duration = diff(c(0, feedback))) |>
  ungroup()

# Mean duration by step number; steps with few observations take the mean of
# the last well-observed step.
step_means <- function(d, min_n = 50) {
  s <- d |> group_by(step) |> summarise(m = mean(duration), n = n())
  last_ok <- max(s$step[s$n >= min_n])
  out <- s$m[match(pmin(seq_len(max_samples), last_ok), s$step)]
  stopifnot(!anyNA(out))
  out
}
mean_dur_group <- step_means(dur_group)
mean_dur_solo  <- step_means(dur_solo)

# Durations of every group trial (rows: steps 1..max_samples) under the
# observed pace and under the solo pace
trial_durations <- dur_group |>
  group_by(group_id, trial_number) |>
  summarise(
    relative = mean(duration / mean_dur_group[step]),
    observed = list({
      out <- mean_dur_group * relative
      out[step] <- duration
      out
    }),
    solo = list(mean_dur_solo * relative),
    .groups = "drop"
  )
design <- design |>
  left_join(trial_durations, by = c("group_id", "trial_number"))
stopifnot(!anyNA(design$relative))
design_by_group <- split(design, design$group_id)


# Simulation -----------------------------------------------------------------

scenarios <- tribble(
  ~scenario,              ~social, ~pace,
  "fitted",               TRUE,    "observed",
  "no_social",            FALSE,   "observed",
  "solo_pace",            TRUE,    "solo",
  "no_social_solo_pace",  FALSE,   "solo"
)

# One group playing its sequence of problems with one posterior draw
simulate_group <- function(g, params, social, pace) {
  subjs <- members_by_group[[g]]
  pars  <- params[subjs, , drop = FALSE]
  if (!social) pars[, social_stop_params] <- 0
  des   <- design_by_group[[g]]

  trial_pace <- numeric(nrow(des))   # s per sample of each simulated trial
  out <- vector("list", nrow(des))
  for (j in seq_len(nrow(des))) {
    durations <- des[[pace]][[j]]
    # Standardized pace of the preceding trials; 0 (the mean) in the first one
    pace_past <- if (j == 1) 0 else
      (log(mean(trial_pace[seq_len(j - 1)])) -
        extra_scales$pace_past[["center"]]) / extra_scales$pace_past[["scale"]]
    sim <- do.call(simulate_group_full, c(
      list(group_size = length(subjs), n_trials = 1L, max_samples = max_samples,
        subject_id = subjs,
        step_duration = durations,
        pace_trial_scale = extra_scales$pace_trial, pace_past = pace_past,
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
    # Pace of the trial: time until the last member's last sample, divided by
    # the number of steps
    n_steps <- max(sim$n_samples)
    trial_pace[j] <- sum(durations[seq_len(n_steps)]) / n_steps
    out[[j]] <- tibble(group_id = g, subj = subjs,
      trial_number = des$trial_number[j], n_samples = sim$n_samples,
      choice_order = sim$choice_order, pace = trial_pace[j])
  }
  bind_rows(out)
}

sim_path <- here("output/sim/lockstep_counterfactual.rds")
if (file.exists(sim_path)) {
  sims <- readRDS(sim_path)
} else {
  sims <- mclapply(seq_len(n_draws), \(r) {
    pmap_dfr(scenarios, \(scenario, social, pace) {
      map_dfr(names(members_by_group),
        \(g) simulate_group(g, subj_draws[[r]], social, pace)) |>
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

# Per replicate: mean number of samples, mean of the first decider of each
# group trial, and mean pace of the simulated trials
by_rep <- sims |>
  group_by(scenario, rep, group_id, trial_number) |>
  summarise(n = mean(n_samples), k = n(), first_n = min(n_samples),
    pace = first(pace), .groups = "drop") |>
  group_by(scenario, rep) |>
  summarise(n = weighted.mean(n, k), first_n = mean(first_n),
    pace = mean(pace), .groups = "drop") |>
  mutate(scenario = factor(scenario, levels = scenarios$scenario))

cat("\nObserved mean number of samples: group", round(obs_group, 2),
  " solo", round(obs_solo, 2),
  "\nObserved first decider (group):", round(obs_first, 2), "\n")
cat("\nPredicted (mean and 95% interval over", n_draws, "posterior draws)\n")
print(
  by_rep |>
    group_by(scenario) |>
    summarise(n_samples = interval(n), first_decider = interval(first_n),
      s_per_sample = interval(pace),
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
    transmute(
      no_social = no_social - fitted,
      solo_pace = solo_pace - fitted,
      no_social_solo_pace = no_social_solo_pace - fitted
    ) |>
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
