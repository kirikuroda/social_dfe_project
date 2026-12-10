# Fit all Stan models in one go (for the server):
#   1. the main models, solo.stan and group_full.stan (02_fit_main.R)
#   2. the lockstep robustness models (08_lockstep.R)
#   3. the counterfactual simulations from the group model with the pace split
#      into own response time and waiting time
#      (13_lockstep_counterfactual_split.R). They need the fit of
#      group_pace_split_ndec, so that variant must be fitted in step 2 or
#      already be in output/fit/. Existing simulations are not rerun; delete
#      output/sim/lockstep_counterfactual_split.rds and
#      output/fit/subj_draws_group_pace_split_ndec.rds after refitting.
#
# Which models are fitted is set inside each script (`models_to_fit`,
# `variants_to_fit`). Note that 02_fit_main.R OVERWRITES existing fits, whereas
# 08_lockstep.R skips a variant whose fit already exists in output/fit/.
#
# Run from the project root, e.g.
#   nohup Rscript analysis/run_fits.R > run_fits.log 2>&1 &

library(here)

# source(here("analysis/02_fit_main.R"))
source(here("analysis/08_lockstep.R"))
source(here("analysis/13_lockstep_counterfactual_split.R"))
