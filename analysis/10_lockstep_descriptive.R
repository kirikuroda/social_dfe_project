# Descriptive checks for the lockstep robustness analysis (no model fitting)
#
# Do longer rounds, rather than social information, make participants in the
# group condition stop earlier? Two checks that do not rely on the Stan models:
#
#   1. First-deciding member. Until the first member decides, nobody in a group
#      has seen a peer's choice, but everyone has already been slowed down by
#      the lockstep procedure. The number of samples drawn by the first decider
#      of each real group is compared with the first decider of nominal groups:
#      solo participants drawn at random into groups of the same sizes, matched
#      on the problem (option_id).
#   2. Pace of the group. Pace is the time until the feedback for the second
#      sample, divided by 2 (s per sample). No member can stop before the second
#      sample, so the measure does not depend on how many samples were drawn.
#      (a) Between groups: do slower groups draw fewer samples?
#      (b) Within participants: are fewer samples drawn after a slower round?
#
# The results are printed; nothing is saved.

library(tidyverse)
library(here)
source(here("function/R/utils.R"))   # parse_list_string()
load(here("data/data.rda"))

set.seed(1)
n_rep <- 5000

df <- df_trials |>
  transmute(
    subject_id, condition, group_id, trial_number, option_id,
    n    = n_samples_self,
    pace = map_dbl(feedback_time_samples,
      \(x) parse_list_string(x)[2] / 2) / 1000
  )
df_group <- df |> filter(condition == "group")
df_solo  <- df |> filter(condition == "solo")

group_sizes <- df_group |>
  distinct(group_id, subject_id) |>
  count(group_id) |>
  pull(n)


# 1. First-deciding member ---------------------------------------------------

# Real groups: the first decider is the member with the fewest samples.
first_real <- df_group |>
  group_by(group_id, option_id) |>
  summarise(first_n = min(n), n_tied = sum(n == min(n)), .groups = "drop")
first_real_by_group <- first_real |>
  group_by(group_id) |>
  summarise(first_n = mean(first_n))

# Nominal groups: one random partition of the solo participants into groups of
# the same sizes as the real groups; returns the mean first-decider sample size.
n_solo <- df_solo |>
  select(subject_id, option_id, n) |>
  pivot_wider(names_from = option_id, values_from = n) |>
  column_to_rownames("subject_id") |>
  as.matrix()

mean_first_nominal <- function() {
  ids   <- sample(nrow(n_solo), sum(group_sizes))
  group <- rep(seq_along(group_sizes), group_sizes)
  mean(sapply(split(ids, group),
    \(i) apply(n_solo[i, , drop = FALSE], 2, min)))
}

real_mean <- mean(first_real$first_n)
real_boot <- replicate(n_rep,
  mean(sample(first_real_by_group$first_n, replace = TRUE)))
nominal   <- replicate(n_rep, mean_first_nominal())
# Uncertainty of the difference: resampled real groups against random nominal
# partitions.
difference <- real_boot - nominal

interval <- function(x) round(quantile(x, c(0.025, 0.975)), 2)

cat("\n1. First-deciding member: mean number of samples\n")
cat("  real groups:    ", round(real_mean, 2),
  " 95% CI (bootstrap over groups):", interval(real_boot), "\n")
cat("  nominal groups: ", round(mean(nominal), 2),
  " 95% range over partitions:", interval(nominal), "\n")
cat("  difference:     ", round(real_mean - mean(nominal), 2),
  " 95% interval:", interval(difference), "\n")
cat("  share of real rounds with a tie for first:",
  round(mean(first_real$n_tied > 1), 2), "\n")
cat("  s per sample over the first two samples: group",
  round(mean(df_group$pace), 2), " solo", round(mean(df_solo$pace), 2), "\n")
print(
  first_real |>
    left_join(tibble(group_id = sort(unique(df_group$group_id))) |>
      left_join(df_group |> distinct(group_id, subject_id) |> count(group_id,
        name = "size"), by = "group_id"), by = "group_id") |>
    group_by(size) |>
    summarise(n_groups = n_distinct(group_id), first_n = mean(first_n))
)


# 2. Pace of the group -------------------------------------------------------

# (a) Between groups
by_group <- df_group |>
  group_by(group_id) |>
  summarise(pace = mean(pace), n = mean(n)) |>
  left_join(first_real_by_group, by = "group_id")

cat("\n2a. Between groups (", nrow(by_group), "groups )\n")
for (y in c("n", "first_n")) {
  ct <- cor.test(by_group$pace, by_group[[y]])
  cat("  pace vs", y, ": r =", round(ct$estimate, 2),
    " 95% CI:", round(ct$conf.int, 2), "\n")
}

# (b) Within participants: slope of log(n) on the pace of the group in the
# preceding round (per 1 s per sample), controlling for the trial number. The
# slopes are averaged within groups and tested across groups.
pace_round <- df_group |>
  group_by(group_id, trial_number) |>
  summarise(pace = mean(pace), .groups = "drop") |>
  arrange(group_id, trial_number) |>
  group_by(group_id) |>
  mutate(pace_prev = lag(pace), pace_prior = lag(cummean(pace))) |>
  ungroup() |>
  select(-pace)

slopes <- df_group |>
  left_join(pace_round, by = c("group_id", "trial_number")) |>
  filter(!is.na(pace_prev)) |>
  group_by(group_id, subject_id) |>
  summarise(
    preceding_round  = coef(lm(log(n) ~ pace_prev + trial_number))[[2]],
    all_prior_rounds = coef(lm(log(n) ~ pace_prior + trial_number))[[2]],
    .groups = "drop"
  ) |>
  group_by(group_id) |>
  summarise(across(c(preceding_round, all_prior_rounds), mean))

cat("\n2b. Within participants: slope of log(n) per 1 s per sample\n")
for (v in c("preceding_round", "all_prior_rounds")) {
  tt <- t.test(slopes[[v]])
  cat(" ", v, ":", round(tt$estimate, 3),
    " 95% CI:", round(tt$conf.int, 3), "\n")
}
cat("  mean number of samples: group", round(mean(df_group$n), 2),
  " solo", round(mean(df_solo$n), 2), "\n")
