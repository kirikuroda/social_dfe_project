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
#            no preceding round, is set to the mean. In the solo condition it
#            is the participant's own pace in the preceding round.
#   pace_trial  pace of the current round so far (log s per sample): the time
#            from the start of the round to the feedback for the current
#            sample, divided by the number of samples drawn so far. Unlike
#            `elapsed` it is not tied to the step number.
#   pace_past  pace of the preceding rounds (log s per sample). For each round
#            the pace is the time until every member has drawn their last
#            sample, divided by the number of steps of that round (the largest
#            number of samples drawn by a member); these are averaged over all
#            preceding rounds. Dividing by the number of steps keeps it from
#            reflecting how many samples were drawn. The first round is set to
#            the mean. In the solo condition both paces are the participant's
#            own.
#   pace_own, pace_wait  the pace of the current round split into its two parts
#            (s per sample; pace_own as log, pace_wait as log1p because it can
#            be zero). The time up to the feedback for the current
#            sample is the sum of the participant's own response times (from
#            the previous feedback to the own key press) and of the time spent
#            waiting for the others (from the own key press to the feedback).
#            pace_own is the first sum divided by the number of samples drawn
#            so far, pace_wait the second. In the solo condition there is no
#            waiting, so pace_own equals pace_trial and pace_wait is not used.
#   dec2-4  indicators that at least 2, 3, 4 peers have decided. Together with
#            dec1 (at least 1 peer; the parameter beta_social_intercept of the
#            Stan models) they give one stopping offset per number of decided
#            peers.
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
  # Reduced set: the two paces and the number of decided peers
  group_pace_ndec = c("pace_trial", "pace_past", "dec2", "dec3", "dec4"),
  solo_time       = c("elapsed"),
  solo_time_pace  = c("elapsed", "pace_prev"),
  solo_pace       = c("pace_trial", "pace_past"),
  # Pace of the current round split into own response time and waiting time
  group_pace_split_ndec = c("pace_own", "pace_wait", "pace_past",
    "dec2", "dec3", "dec4"),
  solo_pace_own   = c("pace_own", "pace_past")
)

# Models to fit: any of the names in `variants`. Remove the ones you do not
# want to run.
variants_to_fit <- c(
  # "group_time",
  # "group_ndec",
  # "group_time_ndec",
  # "group_time_ndec_last",
  # "group_time_ndec_last_pace",
  # "solo_time",
  # "solo_time_pace",
  # "group_pace_ndec",
  # "solo_pace",
  "group_pace_split_ndec",
  "solo_pace_own"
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
    elapsed   = feedback / 1000,
    pace_trial = log(elapsed / sample_id),
    # Own response time: from the previous feedback (the start of the round
    # for the first sample) to the own key press. elapsed = own time + wait.
    # The floor of 1 ms covers one solo round whose first key press was logged
    # at 0 ms (its first step is not stopping-eligible).
    pace_own  = log(pmax(cumsum(press - lag(feedback, default = 0)), 1) /
      1000 / sample_id),
    # log1p rather than log, so that no waiting (0 s per sample, as in the
    # solo condition) is a finite value not far below the range of the group
    # condition
    pace_wait = log1p(wait / sample_id)
  ) |>
  ungroup() |>
  select(subject_id, trial_number, sample_id, wait, wait_last, elapsed,
    pace_trial, pace_own, pace_wait)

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
    !anyNA(out$wait), !anyNA(out$wait_last), !anyNA(out$elapsed),
    all(is.finite(out$pace_trial)), all(is.finite(out$pace_own))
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

# Pace in the preceding round. In each round the pace is the time until the
# feedback for the second sample, divided by 2; in the group condition it is
# averaged over the members (group pace), in the solo condition it is the
# participant's own. The log is taken because it is right-skewed. The preceding
# round is the previous trial of the participant in the data (attention-check
# trials are not included). It is NA in the first round, which is set to the
# mean below.
df_pace <- df_trials |>
  transmute(
    subject_id, condition, group_id, trial_number,
    pace = map_dbl(feedback_time_samples,
      \(x) parse_list_string(x)[2] / 2) / 1000
  ) |>
  group_by(condition, group_id, trial_number,
    unit = if_else(condition == "group", NA_character_, subject_id)) |>
  mutate(pace = mean(pace)) |>
  ungroup() |>
  arrange(subject_id, trial_number) |>
  group_by(subject_id) |>
  mutate(pace_prev = log(lag(pace))) |>
  ungroup() |>
  select(subject_id, trial_number, pace_prev)

# Pace of the preceding rounds. In each round the pace is the time until every
# member has received the feedback for their last sample, divided by the number
# of steps of the round (the largest number of samples drawn by a member); in
# the solo condition it is the participant's own time and number of samples.
# The time of the consequential choice is not included. pace_past is the log of
# the mean of these paces over all preceding rounds, NA in the first round.
df_pace_past <- df_trials |>
  transmute(
    subject_id, condition, group_id, trial_number,
    n_steps  = map_int(rt_sampling, \(x) length(parse_list_string(x))),
    duration = map2_dbl(feedback_time_samples, n_steps,
      \(x, n) parse_list_string(x)[n]) / 1000
  ) |>
  group_by(condition, group_id, trial_number,
    unit = if_else(condition == "group", NA_character_, subject_id)) |>
  mutate(pace = max(duration) / max(n_steps)) |>
  ungroup() |>
  arrange(subject_id, trial_number) |>
  group_by(subject_id) |>
  mutate(pace_past = log(lag(cummean(pace)))) |>
  ungroup() |>
  select(subject_id, trial_number, pace_past)

seg_group <- seg_group |>
  left_join(df_pace, by = c("subject_id", "trial_number")) |>
  left_join(df_pace_past, by = c("subject_id", "trial_number"))
seg_solo <- seg_solo |>
  left_join(df_pace, by = c("subject_id", "trial_number")) |>
  left_join(df_pace_past, by = c("subject_id", "trial_number"))
stopifnot(
  nrow(seg_group) == nrow(df_sampling_group),
  identical(seg_group$trial_id, df_sampling_group$trial_id),
  nrow(seg_solo) == nrow(df_sampling_solo),
  identical(seg_solo$trial_id, df_sampling_solo$trial_id)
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
  # Solo: centered on its own mean (so the first round, set to 0, is at the
  # solo mean) but divided by the group SD, so the pace_prev coefficient is per
  # the same change in log pace in both conditions. The group scaling is
  # unchanged, so fit_group_time_ndec_last_pace stays valid.
  pace_prev_solo = c(
    center = mean(seg_solo$pace_prev[seg_solo$can_stop], na.rm = TRUE),
    scale = sd(seg_group$pace_prev[seg_group$can_stop], na.rm = TRUE)),
  elapsed = c(center = mean(elapsed_pool), scale = sd(elapsed_pool)),
  # pace_trial and pace_past: as for pace_prev, each condition is centered on
  # its own mean and both are divided by the group SD.
  pace_trial = c(center = mean(seg_group$pace_trial[seg_group$can_stop]),
    scale = sd(seg_group$pace_trial[seg_group$can_stop])),
  pace_trial_solo = c(center = mean(seg_solo$pace_trial[seg_solo$can_stop]),
    scale = sd(seg_group$pace_trial[seg_group$can_stop])),
  pace_past = c(
    center = mean(seg_group$pace_past[seg_group$can_stop], na.rm = TRUE),
    scale = sd(seg_group$pace_past[seg_group$can_stop], na.rm = TRUE)),
  pace_past_solo = c(
    center = mean(seg_solo$pace_past[seg_solo$can_stop], na.rm = TRUE),
    scale = sd(seg_group$pace_past[seg_group$can_stop], na.rm = TRUE)),
  # pace_own: as for the other paces, centered within condition and divided by
  # the group SD. pace_wait exists only in the group condition.
  pace_own = c(center = mean(seg_group$pace_own[seg_group$can_stop]),
    scale = sd(seg_group$pace_own[seg_group$can_stop])),
  pace_own_solo = c(center = mean(seg_solo$pace_own[seg_solo$can_stop]),
    scale = sd(seg_group$pace_own[seg_group$can_stop])),
  pace_wait = c(center = mean(seg_group$pace_wait[seg_group$can_stop]),
    scale = sd(seg_group$pace_wait[seg_group$can_stop]))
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
# After standardization the first round (no preceding round) is set to 0, i.e.
# the mean of the condition.
seg_solo_z  <- standardize(seg_solo) |>
  mutate(
    pace_prev = (pace_prev - extra_scales$pace_prev_solo[["center"]]) /
      extra_scales$pace_prev_solo[["scale"]],
    pace_prev = replace_na(pace_prev, 0),
    pace_trial = (pace_trial - extra_scales$pace_trial_solo[["center"]]) /
      extra_scales$pace_trial_solo[["scale"]],
    pace_past = (pace_past - extra_scales$pace_past_solo[["center"]]) /
      extra_scales$pace_past_solo[["scale"]],
    pace_past = replace_na(pace_past, 0),
    pace_own = (pace_own - extra_scales$pace_own_solo[["center"]]) /
      extra_scales$pace_own_solo[["scale"]]
  )
seg_group_z <- standardize(seg_group) |>
  mutate(
    pace_prev = (pace_prev - extra_scales$pace_prev[["center"]]) /
      extra_scales$pace_prev[["scale"]],
    pace_prev = replace_na(pace_prev, 0),
    pace_trial = (pace_trial - extra_scales$pace_trial[["center"]]) /
      extra_scales$pace_trial[["scale"]],
    pace_past = (pace_past - extra_scales$pace_past[["center"]]) /
      extra_scales$pace_past[["scale"]],
    pace_past = replace_na(pace_past, 0),
    pace_own = (pace_own - extra_scales$pace_own[["center"]]) /
      extra_scales$pace_own[["scale"]],
    pace_wait = (pace_wait - extra_scales$pace_wait[["center"]]) /
      extra_scales$pace_wait[["scale"]]
  )

saveRDS(extra_scales, here("output/fit/lockstep_scales.rds"))

# Diagnostics: how strongly the covariates overlap with the step number and
# with each other, and how many stopping-eligible steps each
# step x decided-peers cell holds.
message("Scales (s): ", paste(capture.output(str(extra_scales)), collapse = "\n"))
print(round(cor(
  seg_group |> filter(can_stop) |>
    select(step = sample_id, wait, wait_last, elapsed, pace_prev, pace_trial,
      pace_past, pace_own, pace_wait, n_decided),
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
  x_extra <- as.matrix(seg[, cols])
  stopifnot(all(is.finite(x_extra)))
  c(base, list(K = length(cols), x_extra = x_extra))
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
