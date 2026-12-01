# Fit the two main models (Stan/cmdstanr): solo.stan and group_full.stan
#
# Stand-alone runner for the server. It fits the same models, with the same
# data and sampler settings, as the corresponding sections of 02_modeling.R,
# without the brms regressions and the alternative group models.
#
# Choose the models to fit in `models_to_fit` below, then run the script (e.g.
# Source in RStudio).
#
# Unlike 02_modeling.R, this script does NOT skip a model whose fit already
# exists: it refits and OVERWRITES output/fit/fit_solo.rds and
# output/fit/fit_group_full.rds. Move the old files away first if you want to
# keep them.

library(tidyverse)
library(here)
library(cmdstanr)
# stan_data_solo, stan_data_group (also writes output/fit/group_scales.rds)
source(here("analysis/02_stan_data.R"))

# Models to fit. Remove the one you do not want to run.
models_to_fit <- c("solo", "group_full")
stopifnot(all(models_to_fit %in% c("solo", "group_full")))

dir.create(here("output/fit"), recursive = TRUE, showWarnings = FALSE)


# Solo condition model -------------------------------------------------------

if ("solo" %in% models_to_fit) {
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

  fit_solo$save_object(here("output/fit/fit_solo.rds"))
  print(fit_solo$summary("mu"))
}


# Full model for the group condition -----------------------------------------

if ("group_full" %in% models_to_fit) {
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

  fit_group_full$save_object(here("output/fit/fit_group_full.rds"))
  print(fit_group_full$summary("mu"))
}
