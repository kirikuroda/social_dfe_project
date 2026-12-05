# Lockstep robustness models (Stan/cmdstanr)
#
# Does the time cost of the lockstep procedure account for stopping in the group
# condition? The full models are refitted with extra stopping covariates:
#
#   wait     time spent waiting for group members, summed over the samples drawn
#            so far in the round (s). For each sample this is the interval
#            between the participant's own key press and the onset of the
#            outcome feedback, which appears once every member has responded.
#   wait_last  the same interval for the current sample only (s, entered as
#            log1p because it is right-skewed and can be zero): the wait
#            experienced just before the stopping decision, as opposed to the
#            cumulative `wait`.
#   elapsed  time elapsed from the start of the round to the onset of the
#            feedback for the current sample (s).
#   pace_prev  pace of the group in the preceding round (log s per sample): the
#            time until the feedback for the second sample, divided by 2. No
#            member can stop before the second sample, so this measures how
#            slowly the group moves independently of how many samples were
#            drawn. It is constant within a round; the first round, which has
#            no preceding round, is set to the mean.
#   dec2-4  indicators that at least 2, 3, 4 peers have decided. Together with
#            beta_social_intercept (at least 1 peer) they give one stopping
#            offset per number of decided peers.
#
# All covariates describe what the participant has experienced when deciding
# whether to stop after sample t, i.e. up to the feedback for sample t.
#
# The base Stan inputs come from 02_stan_data.R, so these models differ from
# solo.stan / group_full.stan (02_fit_main.R) only in the extra covariates.
#
# Choose the models to fit in `variants_to_fit` below, then run the script
# (e.g. Source in RStudio). Each fit is cached in output/fit/fit_<variant>.rds;
# delete the file to re-run.

library(tidyverse)
library(here)
library(cmdstanr)
# stan_data_solo, stan_data_group, df_sampling_solo, df_sampling_group;
# also loads data/data.rda and parse_list_string()
source(here("analysis/02_stan_data.R"))

variants <- list(
  group_time      = c("wait", "elapsed"),
  group_ndec      = c("dec2", "dec3", "dec4"),
  group_time_ndec = c("wait", "elapsed", "dec2", "dec3", "dec4"),
  group_time_ndec_last = c("wait", "wait_last", "elapsed", "dec2", "dec3", "dec4"),
  group_time_ndec_last_pace = c("wait", "wait_last", "elapsed", "pace_prev",
    "dec2", "dec3", "dec4"),
  solo_time       = c("elapsed")
)

# Models to fit: any of the names in `variants`. Remove the ones you do not
# want to run.
variants_to_fit <- c(
  # "group_time",
  # "group_ndec",
  "group_time_ndec",
  "group_time_ndec_last",
  "group_time_ndec_last_pace",
  "solo_time"
)
stopifnot(all(variants_to_fit %in% names(variants)))


# Timing of every sample ---------------------------------------------------

# rt_sampling:           key press for sample t, ms from the start of the round
# feedback_time_samples: onset of the feedback for sample t, ms from the start
#                        of the round (it has one more entry when the feedback
#                        for the consequential choice was also logged)
# The feedback appears as soon as all members have responded, so
# feedback - key press is the time the participant waited for the others
# (close to zero in the solo condition).
df_timing <- df_trials |>
  transmute(
    subject_id, trial_number,
    press    = map(rt_sampling, parse_list_string),
    feedback = map2(feedback_time_samples, press,
      \(x, p) parse_list_string(x)[seq_along(p)])
  ) |>
  unnest(c(press, feedback)) |>
  group_by(subject_id, trial_number) |>
  mutate(
    sample_id = row_number(),
    wait_last = log1p((feedback - press) / 1000),
    wait      = cumsum(feedback - press) / 1000,
    elapsed   = feedback / 1000
  ) |>
  ungroup() |>
  select(subject_id, trial_number, sample_id, wait, wait_last, elapsed)

# Attach the covariates to the sample-level rows in their original order (the
# order of the segment-level Stan vectors), and flag
# the stopping-eligible steps (the `can_stop` rule of the .stan files: both
# options sampled at least once, or the terminal step).
add_covariates <- function(df_seg) {
  out <- df_seg |>
    select(subject_id, trial_number, trial_id, sample_id, sampled_option,
      any_of(c("a_chosen", "b_chosen"))) |>
    left_join(df_timing, by = c("subject_id", "trial_number", "sample_id")) |>
    group_by(trial_id) |>
    mutate(
      can_stop = (cummax(as.integer(sampled_option == 0)) == 1 &
        cummax(as.integer(sampled_option == 1)) == 1) |
        sample_id == max(sample_id)
    ) |>
    ungroup()
  stopifnot(
    nrow(out) == nrow(df_seg),
    identical(out$trial_id, df_seg$trial_id),
    !anyNA(out$wait), !anyNA(out$wait_last), !anyNA(out$elapsed)
  )
  out
}

seg_solo  <- add_covariates(df_sampling_solo)
seg_group <- add_covariates(df_sampling_group) |>
  group_by(trial_id) |>
  mutate(n_decided = cumsum(a_chosen + b_chosen)) |>
  ungroup() |>
  mutate(
    dec2 = as.numeric(n_decided >= 2),
    dec3 = as.numeric(n_decided >= 3),
    dec4 = as.numeric(n_decided >= 4)
  )

# Pace of the group in the preceding round. In each round the pace is the time
# until the feedback for the second sample, divided by 2 and averaged over the
# members; the log is taken because it is right-skewed. The preceding round is
# the previous trial of the group in the data (attention-check trials are not
# included). It is NA in the first round, which is set to the mean below.
df_pace <- df_trials |>
  filter(condition == "group") |>
  transmute(
    subject_id, group_id, trial_number,
    pace = map_dbl(feedback_time_samples,
      \(x) parse_list_string(x)[2] / 2) / 1000
  ) |>
  group_by(group_id, trial_number) |>
  mutate(pace = mean(pace)) |>
  ungroup() |>
  arrange(subject_id, trial_number) |>
  group_by(subject_id) |>
  mutate(pace_prev = log(lag(pace))) |>
  ungroup() |>
  select(subject_id, trial_number, pace_prev)

seg_group <- seg_group |>
  left_join(df_pace, by = c("subject_id", "trial_number"))
stopifnot(
  nrow(seg_group) == nrow(df_sampling_group),
  identical(seg_group$trial_id, df_sampling_group$trial_id)
)

# Center and scale the time covariates over the stopping-eligible steps, as for
# the other stopping predictors. Elapsed time is standardized over both
# conditions so its coefficient is comparable between the solo and group
# models; waiting time exists only in the group condition. The indicators are
# left as 0/1.
elapsed_pool <- c(seg_solo$elapsed[seg_solo$can_stop],
  seg_group$elapsed[seg_group$can_stop])
extra_scales <- list(
  wait    = c(center = mean(seg_group$wait[seg_group$can_stop]),
    scale = sd(seg_group$wait[seg_group$can_stop])),
  wait_last = c(center = mean(seg_group$wait_last[seg_group$can_stop]),
    scale = sd(seg_group$wait_last[seg_group$can_stop])),
  pace_prev = c(
    center = mean(seg_group$pace_prev[seg_group$can_stop], na.rm = TRUE),
    scale = sd(seg_group$pace_prev[seg_group$can_stop], na.rm = TRUE)),
  elapsed = c(center = mean(elapsed_pool), scale = sd(elapsed_pool))
)
standardize <- function(seg) {
  seg |>
    mutate(
      wait    = (wait - extra_scales$wait[["center"]]) /
        extra_scales$wait[["scale"]],
      wait_last = (wait_last - extra_scales$wait_last[["center"]]) /
        extra_scales$wait_last[["scale"]],
      elapsed = (elapsed - extra_scales$elapsed[["center"]]) /
        extra_scales$elapsed[["scale"]]
    )
}
seg_solo_z  <- standardize(seg_solo)
# The pace of the preceding round exists only in the group condition. After
# standardization the first round of each group (no preceding round) is set to
# 0, i.e. the mean.
seg_group_z <- standardize(seg_group) |>
  mutate(
    pace_prev = (pace_prev - extra_scales$pace_prev[["center"]]) /
      extra_scales$pace_prev[["scale"]],
    pace_prev = replace_na(pace_prev, 0)
  )

saveRDS(extra_scales, here("output/fit/lockstep_scales.rds"))

# Diagnostics: how strongly the covariates overlap with the step number and
# with each other, and how many stopping-eligible steps each
# step x decided-peers cell holds.
message("Scales (s): ", paste(capture.output(str(extra_scales)), collapse = "\n"))
print(round(cor(
  seg_group |> filter(can_stop) |>
    select(step = sample_id, wait, wait_last, elapsed, pace_prev, n_decided),
  use = "pairwise.complete.obs"
), 2))
print(with(
  seg_group |> filter(can_stop),
  table(step = cut(sample_id, c(1, 2, 3, 4, 6, 8, 10, 15, 40)), n_decided)
))

# Stan data for one variant: the base data list plus K and x_extra.
make_stan_data <- function(variant) {
  is_group <- str_starts(variant, "group")
  seg  <- if (is_group) seg_group_z else seg_solo_z
  base <- if (is_group) stan_data_group else stan_data_solo
  cols <- variants[[variant]]
  c(base, list(K = length(cols), x_extra = as.matrix(seg[, cols])))
}


# Fit models -----------------------------------------------------------------

for (variant in variants_to_fit) {
  fit_path <- here("output/fit", paste0("fit_", variant, ".rds"))
  if (file.exists(fit_path)) next

  is_group <- str_starts(variant, "group")
  model <- cmdstan_model(
    here("function/Stan",
      if (is_group) "group_full_extra.stan" else "solo_extra.stan"),
    cpp_options = list(stan_threads = TRUE)
  )

  sampler_args <- list(
    data              = make_stan_data(variant),
    seed              = 1,
    chains            = 4,
    parallel_chains   = 4,
    threads_per_chain = 20,
    iter_warmup       = 2500,
    iter_sampling     = 2500,
    refresh           = 100
  )
  # Same sampler settings as fit_group_full / fit_solo in 02_modeling.R
  if (is_group) {
    sampler_args$max_treedepth <- 12
    sampler_args$adapt_delta   <- 0.95
  }
  fit <- do.call(model$sample, sampler_args)
  fit$save_object(fit_path)

  # Population-level coefficients of the extra covariates, in the order given
  # in `variants`
  print(variant)
  print(variants[[variant]])
  print(fit$summary(c("mu_x", "mu")))
}
