# Figure for the lockstep robustness analysis: population-level stopping
# coefficients of the baseline group model (group_full) and of the model with
# the extra stopping covariates (group_time_ndec_last; see 08_lockstep.R).
#
#   A  stopping coefficients (posterior mean, 95% credible interval). The two
#      predictors that track how far the round has progressed (step number,
#      elapsed time) are an order of magnitude larger and get their own panel.
#   B  increase in the log-odds of stopping by the number of decided peers:
#      beta_social_intercept plus the dec2-dec4 increments. The baseline model
#      has a single offset for "at least one peer has decided".
#
# The population-level draws are cached in output/fit/pop_draws_lockstep.rds;
# delete the file after refitting.
#
# Output: output/figure/lockstep-stopping.pdf (and .png for docs/).

library(tidyverse)
library(here)
library(posterior)
library(patchwork)
source(here("function/R/plot_settings.R"))

models <- c(
  group_full           = "Baseline",
  group_time_ndec_last = "With time and peer-count covariates"
)


# Population-level draws -----------------------------------------------------

draws_path <- here("output/fit/pop_draws_lockstep.rds")
if (file.exists(draws_path)) {
  pop_draws <- readRDS(draws_path)
} else {
  pop_draws <- imap(models, \(label, name) {
    fit  <- readRDS(here("output/fit", paste0("fit_", name, ".rds")))
    vars <- if (name == "group_full") "mu" else c("mu", "mu_x")
    as_draws_df(fit$draws(vars))
  })
  saveRDS(pop_draws, draws_path)
}

summarise_coef <- function(x) {
  tibble(mean = mean(x), lower = quantile(x, 0.025), upper = quantile(x, 0.975))
}


# Panel A: stopping coefficients ---------------------------------------------

# Rows of mu / mu_x as documented in group_full_extra.stan and 08_lockstep.R.
# beta_intercept is omitted (several predictors are scaled but not centered, so
# it has no direct interpretation); beta_social_intercept and dec2-dec4 are
# shown in Panel B.
coefs <- tribble(
  ~variable,  ~label,                         ~panel,
  "mu[2]",    "Step number",                  "progress",
  "mu_x[3]",  "Elapsed time",                 "progress",
  "mu[3]",    "Trial number",                 "other",
  "mu[4]",    "Outcome size",                 "other",
  "mu[5]",    "Outcome extremity",            "other",
  "mu[6]",    "Both outcomes seen",           "other",
  "mu[7]",    "Own evidence strength",        "other",
  "mu[8]",    "Social evidence strength",     "other",
  "mu[10]",   "Own-social agreement",         "other",
  "mu_x[1]",  "Waiting time (cumulative)",    "other",
  "mu_x[2]",  "Waiting time (last sample)",   "other"
)

coef_summary <- imap(pop_draws, \(d, name) {
  coefs |>
    filter(variable %in% names(d)) |>
    mutate(est = map(variable, \(v) summarise_coef(d[[v]]))) |>
    unnest(est) |>
    mutate(model = models[[name]])
}) |>
  bind_rows() |>
  mutate(
    label = factor(label, levels = rev(coefs$label)),
    model = factor(model, levels = models)
  )

col_model   <- setNames(c(col_dark, col_teal), models)
shape_model <- setNames(c(1, 16), models)

theme_lockstep <- list(
  theme_minimal(base_size = 8),
  theme(
    axis.line          = element_line(color = col_dark),
    axis.text          = element_text(color = col_dark),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title         = element_text(size = 8, face = "bold"),
    text               = element_text(color = col_dark)
  ),
  theme_transparent
)

plot_coefs <- function(which_panel, title, x_lab) {
  coef_summary |>
    filter(panel == which_panel) |>
    ggplot(aes(mean, label, color = model, shape = model)) +
    geom_vline(xintercept = 0, color = col_grey, linewidth = 0.3) +
    geom_pointrange(aes(xmin = lower, xmax = upper),
      position = position_dodge(width = 0.55),
      size = 0.3, linewidth = 0.5, fill = "white") +
    scale_color_manual(values = col_model, drop = FALSE) +
    scale_shape_manual(values = shape_model, drop = FALSE) +
    labs(x = x_lab, y = NULL, title = title, color = NULL, shape = NULL) +
    theme_lockstep
}

x_lab_beta <- expression(paste("Estimates (", beta, ")"))

p_progress <- plot_coefs("progress", "Progress of the round", NULL) +
  scale_x_continuous(limits = c(0, 4.6), breaks = 0:4)
p_other <- plot_coefs("other", "Evidence and waiting time", x_lab_beta) +
  scale_x_continuous(breaks = seq(-0.4, 0.4, 0.2))


# Panel B: stopping by number of decided peers --------------------------------

d_ext  <- pop_draws$group_time_ndec_last
d_base <- pop_draws$group_full

# dec2-dec4 are the last three extra covariates (see `variants` in
# 08_lockstep.R); their cumulative sums add to beta_social_intercept (mu[9]).
dec_cols <- paste0("mu_x[", 4:6, "]")
offset_summary <- tibble(n_decided = 1:4) |>
  mutate(est = map(n_decided, \(n) {
    summarise_coef(d_ext[["mu[9]"]] +
      rowSums(as.matrix(d_ext[, dec_cols[seq_len(n - 1)], drop = FALSE])))
  })) |>
  unnest(est)

base_offset <- summarise_coef(d_base[["mu[9]"]])

p_offset <- ggplot(offset_summary, aes(n_decided, mean)) +
  geom_hline(yintercept = 0, color = col_grey, linewidth = 0.3) +
  annotate("segment", x = 0.6, xend = 4.4,
    y = base_offset$mean, yend = base_offset$mean,
    color = col_dark, linewidth = 0.4, linetype = "dashed") +
  geom_pointrange(aes(ymin = lower, ymax = upper),
    color = col_teal, shape = 16, size = 0.3, linewidth = 0.5) +
  annotate("text", x = 4.4, y = base_offset$mean - 0.06,
    label = "Baseline: one or more", hjust = 1, vjust = 1,
    size = 7 / .pt, color = col_dark) +
  scale_x_continuous(breaks = 1:4, limits = c(0.6, 4.4)) +
  scale_y_continuous(breaks = seq(0, 2, 0.5)) +
  labs(x = "Number of decided peers",
    y = "Increase in log-odds of stopping",
    title = "Decided peers") +
  theme_lockstep +
  theme(panel.grid.major.y = element_line(), panel.grid.major.x = element_blank())


# Assemble and save ----------------------------------------------------------

fig_lockstep <- (
  ((p_progress + labs(tag = "A")) / p_other +
    plot_layout(heights = c(2, 9), guides = "collect")) |
    (p_offset + labs(tag = "B"))
) +
  plot_layout(widths = c(1.5, 1)) &
  theme(
    legend.position   = "bottom",
    legend.margin     = margin(0, 0, 0, 0),
    plot.tag.position = c(0, 1.01),
    plot.tag          = element_text(hjust = 0, vjust = 1)
  )

save_pdf(fig_lockstep, "lockstep-stopping.pdf", width = 17.8, height = 8.5)
ggsave(file.path(out_dir, "lockstep-stopping.png"), plot = fig_lockstep,
  width = 17.8, height = 8.5, units = "cm", dpi = 300, bg = "white")
