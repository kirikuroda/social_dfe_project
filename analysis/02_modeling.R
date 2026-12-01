# Bayesian parameter estimation (brms and Stan/cmdstanr)

library(tidyverse)
library(here)
library(brms)
library(cmdstanr)
library(magrittr)
library(loo)
library(tidybayes)
load(here("data/data.rda"))
# parse_list_string(), compute_delta_t_at_stop()
source(here("function/R/utils.R"))

# Mixed logistic regression (brms) ---------------------------------------------
# Predict solo choices from n_samples_self x trial_type x rare_outcome.
# Random slopes for n_samples_self, trial_type, and rare_outcome at the subject

fit_choice_solo_brms <- df_trials |>
  filter(condition == "solo") |>
  mutate(n_samples = scale(n_samples_self)) |>
  brm(
    choice_self ~ n_samples * rare_outcome * trial_type +
      (1 + n_samples * rare_outcome * trial_type | subject_id),
    data    = _,
    family  = bernoulli,
    cores   = 4,
    chains  = 4,
    warmup  = 2500,
    iter    = 5000,
    seed    = 1,
    backend = "cmdstanr",
    refresh = 500,
    control = list(adapt_delta = 0.9),
    threads = threading(20),
    file    = here("output/fit/fit_choice_solo_brms.rds")
  )


# Mixed negative binomial regression (brms) ------------------------------------
#
# Predict sample size from condition x trial_type x rare_outcome.
# Random slopes for trial_type and rare_outcome at the subject level.

fit_n_samples_brms <- df_trials |>
  brm(
    n_samples_self ~ condition * trial_type * rare_outcome +
      (1 + trial_type * rare_outcome | subject_id),
    data    = _,
    family  = negbinomial,
    cores   = 4,
    chains  = 4,
    warmup  = 2500,
    iter    = 5000,
    seed    = 1,
    backend = "cmdstanr",
    refresh = 500,
    threads = threading(20),
    file    = here("output/fit/fit_n_samples_brms.rds")
  )


# Rare-outcome experience (brms) -----------------------------------------------
#
# Does the smaller sample size in the group condition lower the probability of
# experiencing a rare (p = 0.1) outcome? For each trial, code whether the
# participant observed the rare outcome of ANY risky option they sampled
# (any_rare, 0/1), pooling over both trial types and both options. Predict
# any_rare from condition (solo = reference) with subject-level random
# intercepts. The per-sample rare rate is ~0.1 in both conditions, so a negative
# condition effect here reflects the lower sample count, not biased sampling.

# Rare payoff value of each risky option: A is risky in every trial; B is risky
# only in risky_risky trials, where its high payoff occurs with p ~ 0.1 (safe B
# has p_b_high == 1 -> NA, contributing no rare outcome).
opt_rare_vals <- df_options |>
  filter(trial_type != "attention_check") |>
  mutate(
    v_a_rare = if_else(rare_outcome == "large", v_a_high, v_a_low),
    v_b_rare = case_when(
      near(p_b_high, 1) ~ NA_real_,
      p_b_high < 0.5    ~ v_b_high,
      TRUE              ~ v_b_low
    )
  ) |>
  select(option_id, v_a_rare, v_b_rare)

# Trial-level any_rare: did any own sample return its option's rare payoff?
# right_join to df_trials keeps trials with zero samples (any_rare = 0).
df_rare_experience <- df_sampling |>
  left_join(opt_rare_vals, by = "option_id") |>
  mutate(rare = (sampled_option == 0 & sampled_outcome == v_a_rare) |
    (sampled_option == 1 & sampled_outcome == v_b_rare)) |>
  group_by(subject_id, trial_number) |>
  summarise(n_rare = sum(rare, na.rm = TRUE), .groups = "drop") |>
  right_join(
    df_trials |> select(subject_id, trial_number, condition),
    by = c("subject_id", "trial_number")
  ) |>
  mutate(
    any_rare  = as.integer(coalesce(n_rare, 0L) >= 1),
    condition = fct_relevel(condition, "solo")  # solo = reference level
  )

fit_rare_experience_brms <- df_rare_experience |>
  brm(
    any_rare ~ condition + (1 | subject_id),
    data    = _,
    family  = bernoulli,
    cores   = 4,
    chains  = 4,
    warmup  = 2500,
    iter    = 5000,
    seed    = 1,
    backend = "cmdstanr",
    refresh = 500,
    threads = threading(20),
    file    = here("output/fit/fit_rare_experience_brms.rds")
  )

# Data for the Stan models -----------------------------------------------------
# stan_data_solo, stan_data_group and the frames they are built from.
source(here("analysis/02_stan_data.R"))

# Solo condition model (Stan/cmdstanr) -----------------------------------------
# solo.stan: sampling + stopping + consequential choice. The choice logit uses a
# single standardized value signal, the se-scaled mean difference
# delta_t = (mean_B - mean_A) / se_diff (the same quantity as the stopping
# stage): tau_mean * delta_t, with tau_mean the inverse temperature on the
# standardized scale. The stopping predictors are unit-SD standardized via
# beta_scale (pooled across conditions).
# Cache: delete output/fit/fit_solo.rds to re-run.

fit_solo_path <- here("output/fit/fit_solo.rds")

if (file.exists(fit_solo_path)) {
  fit_solo <- readRDS(fit_solo_path)
} else {
  model_solo <- cmdstan_model(
    here("function/Stan/solo.stan"),
    cpp_options = list(stan_threads = TRUE)
  )

  fit_solo <- model_solo$sample(
    data              = stan_data_solo,
    seed              = 1,
    chains            = 4,
    parallel_chains   = 4,
    threads_per_chain = 20,
    iter_warmup       = 2500,
    iter_sampling     = 2500,
    refresh           = 100
  )

  dir.create(here("output/fit"), recursive = TRUE, showWarnings = FALSE)
  fit_solo$save_object(fit_solo_path)
}

# Decision biasing model for the group condition (Stan/cmdstanr) ---------------
# Cache: delete output/fit/fit_group_constant.rds to re-run.

fit_group_constant_path <- here("output/fit/fit_group_constant.rds")

if (file.exists(fit_group_constant_path)) {
  fit_group_constant <- readRDS(fit_group_constant_path)
} else {
  model_group_constant <- cmdstan_model(
    here("function/Stan/group_constant.stan"),
    cpp_options = list(stan_threads = TRUE)
  )

  fit_group_constant <- model_group_constant$sample(
    data              = stan_data_group,
    seed              = 1,
    chains            = 4,
    parallel_chains   = 4,
    threads_per_chain = 20,
    iter_warmup       = 2500,
    iter_sampling     = 2500,
    refresh           = 100,
    max_treedepth     = 12,
    adapt_delta       = 0.9
  )

  dir.create(here("output/fit"), recursive = TRUE, showWarnings = FALSE)
  fit_group_constant$save_object(fit_group_constant_path)
}


# Null model for the group condition (Stan/cmdstanr) ---------------------------
# Cache: delete output/fit/fit_group_asocial_choice.rds to re-run.

fit_group_asocial_choice_path <- here("output/fit/fit_group_asocial_choice.rds")

if (file.exists(fit_group_asocial_choice_path)) {
  fit_group_asocial_choice <- readRDS(fit_group_asocial_choice_path)
} else {
  model_group_asocial_choice <- cmdstan_model(
    here("function/Stan/group_asocial_choice.stan"),
    cpp_options = list(stan_threads = TRUE)
  )

  fit_group_asocial_choice <- model_group_asocial_choice$sample(
    data              = stan_data_group,
    seed              = 1,
    chains            = 4,
    parallel_chains   = 4,
    threads_per_chain = 20,
    iter_warmup       = 2500,
    iter_sampling     = 2500,
    refresh           = 100,
    max_treedepth     = 12,
    adapt_delta       = 0.9
  )

  fit_group_asocial_choice$save_object(fit_group_asocial_choice_path)
}


# Value shaping (Stan/cmdstanr) ------------------------------------------------
# Cache: delete output/fit/fit_group_value_shaping.rds to re-run.

fit_group_value_shaping_path <- here("output/fit/fit_group_value_shaping.rds")

if (file.exists(fit_group_value_shaping_path)) {
  fit_group_value_shaping <- readRDS(fit_group_value_shaping_path)
} else {
  model_group_value_shaping <- cmdstan_model(
    here("function/Stan/group_value_shaping.stan"),
    cpp_options = list(stan_threads = TRUE)
  )

  fit_group_value_shaping <- model_group_value_shaping$sample(
    data              = stan_data_group,
    seed              = 1,
    chains            = 4,
    parallel_chains   = 4,
    threads_per_chain = 20,
    iter_warmup       = 2500,
    iter_sampling     = 2500,
    refresh           = 100,
    max_treedepth     = 12,
    adapt_delta       = 0.95
  )

  fit_group_value_shaping$save_object(fit_group_value_shaping_path)
}


# Full model for the group condition (Stan/cmdstanr) ---------------------------
# group_full.stan: pi_copy logit driven by own evidence strength (eta_strength *
# |u_t|) and social evidence strength (eta_social_strength * |s_t|); the
# stopping stage additionally uses the own/social alignment term
# (beta_confirm * align_t).
# The choice-stage alignment term is omitted (not separately identifiable and no
# out-of-sample gain). Shares stan_data_group. Cache: delete
# output/fit/fit_group_full.rds to re-run.

fit_group_full_path <- here("output/fit/fit_group_full.rds")

if (file.exists(fit_group_full_path)) {
  fit_group_full <- readRDS(fit_group_full_path)
} else {
  model_group_full <- cmdstan_model(
    here("function/Stan/group_full.stan"),
    cpp_options = list(stan_threads = TRUE)
  )

  fit_group_full <- model_group_full$sample(
    data              = stan_data_group,
    seed              = 1,
    chains            = 4,
    parallel_chains   = 4,
    threads_per_chain = 20,
    iter_warmup       = 2500,
    iter_sampling     = 2500,
    refresh           = 100,
    max_treedepth     = 12,
    adapt_delta       = 0.95
  )

  fit_group_full$save_object(fit_group_full_path)
}


# LOO-CV: model comparison (group condition) -----------------------------------
loo_group_full             <- fit_group_full$loo()
loo_group_constant         <- fit_group_constant$loo()
loo_group_value_shaping    <- fit_group_value_shaping$loo()
loo_group_asocial_choice   <- fit_group_asocial_choice$loo()

# Ranking among the social-choice models.
loo_compare(
  loo_group_full,
  loo_group_constant,
  loo_group_value_shaping,
  loo_group_asocial_choice
)

save(
  loo_group_full,
  loo_group_constant,
  loo_group_value_shaping,
  loo_group_asocial_choice,
  file = here("output/fit/loo.rda")
)
