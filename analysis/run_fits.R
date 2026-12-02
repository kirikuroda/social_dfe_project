# Fit all Stan models in one go (for the server):
#   1. the main models, solo.stan and group_full.stan (02_fit_main.R)
#   2. the lockstep robustness models (08_lockstep.R)
#
# Which models are fitted is set inside each script (`models_to_fit`,
# `variants_to_fit`). Note that 02_fit_main.R OVERWRITES existing fits, whereas
# 08_lockstep.R skips a variant whose fit already exists in output/fit/.
#
# Run from the project root, e.g.
#   nohup Rscript analysis/run_fits.R > run_fits.log 2>&1 &

library(here)

source(here("analysis/02_fit_main.R"))
source(here("analysis/08_lockstep.R"))
