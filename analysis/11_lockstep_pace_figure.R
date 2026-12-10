# Figures for the pace models of the lockstep robustness analysis: the group
# model with the two paces and the number of decided peers (group_pace_ndec)
# and the solo model with the two paces (solo_pace; see 08_lockstep.R).
#
# Figure 1 (lockstep-pace-stopping)
#   A  stopping coefficients of the baseline group model (group_full) and of
#      group_pace_ndec (posterior mean, 95% credible interval). The sample number
#      is an order of magnitude larger and gets its own panel.
#   B  increase in the log-odds of stopping by the number of decided peers:
#      dec1 (beta_social_intercept) plus the dec2-dec4 increments. The baseline
#      model has a single offset for "at least one peer has decided".
#
# Figure 2 (lockstep-pace-solo-group)
#   The stopping coefficients that group_pace_ndec shares with solo_pace.
#
# The population-level draws are cached in output/fit/pop_draws_lockstep.rds
# (shared with 09_lockstep_figure.R); delete the file after refitting.
#
# Output: output/figure/lockstep-pace-stopping.pdf and
# lockstep-pace-solo-group.pdf, each with an .svg copy for docs/ (converted
# from the PDF with pdftocairo so the text is kept as outlines).

library(tidyverse)
library(here)
library(posterior)
library(patchwork)
source(here("function/R/plot_settings.R"))

models <- c(
  group_full      = "Original",
  group_pace_ndec = "With pace and peer-count covariates"
)


# Population-level draws -----------------------------------------------------

# Fits missing from the cache are read and added to it.
fit_names <- c(names(models), "solo_pace")
draws_path <- here("output/fit/pop_draws_lockstep.rds")
pop_draws <- if (file.exists(draws_path)) readRDS(draws_path) else list()
missing_fits <- setdiff(fit_names, names(pop_draws))
if (length(missing_fits) > 0) {
  for (name in missing_fits) {
    fit  <- readRDS(here("output/fit", paste0("fit_", name, ".rds")))
    vars <- intersect(c("mu", "mu_x"), fit$metadata()$stan_variables)
    pop_draws[[name]] <- as_draws_df(fit$draws(vars))
    rm(fit)
  }
  saveRDS(pop_draws, draws_path)
}

# Save a figure as PDF and as an SVG copy for the report.
save_pdf_svg <- function(plot, name, width, height) {
  save_pdf(plot, paste0(name, ".pdf"), width = width, height = height)
  status <- system2("pdftocairo", c("-svg",
    shQuote(file.path(out_dir, paste0(name, ".pdf"))),
    shQuote(file.path(out_dir, paste0(name, ".svg")))))
  stopifnot(status == 0)
}

summarise_coef <- function(x) {
  tibble(mean = mean(x), lower = quantile(x, 0.025), upper = quantile(x, 0.975))
}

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

x_lab_beta <- expression(paste("Estimates (", beta, ")"))


# Figure 1, Panel A: stopping coefficients ------------------------------------

# Rows of mu / mu_x as documented in group_full_extra.stan and `variants` in
# 08_lockstep.R. beta_intercept is omitted (several predictors are scaled but
# not centered, so it has no direct interpretation); dec1
# (beta_social_intercept) and dec2-dec4 are shown in Panel B.
coefs <- tribble(
  ~variable,  ~label,                         ~panel,
  "mu[2]",    "Sample number",                  "progress",
  "mu[3]",    "Trial number",                 "other",
  "mu[4]",    "Outcome size",                 "other",
  "mu[5]",    "Outcome extremity",            "other",
  "mu[6]",    "Both outcomes seen",           "other",
  "mu[7]",    "Own evidence strength",        "other",
  "mu[8]",    "Social evidence strength",     "other",
  "mu[10]",   "Own-social agreement",         "other",
  "mu_x[1]",  "Pace of the current trial",    "other",
  "mu_x[2]",  "Pace of the preceding trials", "other"
)

coef_summary <- imap(pop_draws[names(models)], \(d, name) {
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

p_progress <- plot_coefs("progress", "Progress of the trial", NULL) +
  scale_x_continuous(limits = c(0, 4.6), breaks = 0:4)
p_other <- plot_coefs("other", "Evidence and pace", x_lab_beta)


# Figure 1, Panel B: stopping by number of decided peers ----------------------

d_ext  <- pop_draws$group_pace_ndec
d_base <- pop_draws$group_full

# dec2-dec4 are the last three extra covariates (see `variants` in
# 08_lockstep.R); their cumulative sums add to dec1 (beta_social_intercept,
# mu[9]).
dec_cols <- paste0("mu_x[", 3:5, "]")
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
    label = "Original: one or more", hjust = 1, vjust = 1,
    size = 7 / .pt, color = col_dark) +
  scale_x_continuous(breaks = 1:4, limits = c(0.6, 4.4)) +
  labs(x = "Number of decided peers",
    y = "Increase in log-odds of stopping",
    title = "Decided peers") +
  theme_lockstep +
  theme(panel.grid.major.y = element_line(), panel.grid.major.x = element_blank())

fig_stopping <- (
  ((p_progress + labs(tag = "A")) / p_other +
    plot_layout(heights = c(1, 9), guides = "collect")) |
    (p_offset + labs(tag = "B"))
) +
  plot_layout(widths = c(1.5, 1)) &
  theme(
    legend.position   = "bottom",
    legend.margin     = margin(0, 0, 0, 0),
    plot.tag.position = c(0, 1.01),
    plot.tag          = element_text(hjust = 0, vjust = 1)
  )

save_pdf_svg(fig_stopping, "lockstep-pace-stopping", width = 17.8, height = 8.5)


# Figure 2: stopping coefficients shared by the solo and group models ---------

# Both paces are centered within condition and divided by the SD of the group
# condition, and the other predictors use scales pooled over the conditions, so
# a coefficient refers to the same change in the predictor in both models.
coefs_shared <- tribble(
  ~label,                         ~variable,  ~panel,
  "Sample number",                  "mu[2]",    "progress",
  "Trial number",                 "mu[3]",    "other",
  "Outcome size",                 "mu[4]",    "other",
  "Outcome extremity",            "mu[5]",    "other",
  "Both outcomes seen",           "mu[6]",    "other",
  "Own evidence strength",        "mu[7]",    "other",
  "Pace of the current trial",    "mu_x[1]",  "other",
  "Pace of the preceding trials", "mu_x[2]",  "other"
)
cond_draws  <- list(solo = pop_draws$solo_pace, group = pop_draws$group_pace_ndec)
cond_labels <- c(solo = "Solo", group = "Group")

shared_summary <- expand_grid(coefs_shared, condition = names(cond_draws)) |>
  mutate(est = map2(condition, variable,
    \(cond, v) summarise_coef(cond_draws[[cond]][[v]]))) |>
  unnest(est) |>
  mutate(
    label     = factor(label, levels = rev(coefs_shared$label)),
    condition = factor(cond_labels[condition], levels = cond_labels)
  )

plot_shared <- function(which_panel, title, x_lab) {
  shared_summary |>
    filter(panel == which_panel) |>
    ggplot(aes(mean, label, color = condition)) +
    geom_vline(xintercept = 0, color = col_grey, linewidth = 0.3) +
    geom_pointrange(aes(xmin = lower, xmax = upper),
      position = position_dodge(width = 0.55),
      size = 0.3, linewidth = 0.5) +
    scale_color_manual(
      values = setNames(col_condition[names(cond_labels)], cond_labels),
      guide = guide_legend(reverse = TRUE)) +
    labs(x = x_lab, y = NULL, title = title, color = NULL) +
    theme_lockstep
}

fig_solo_group <- (
  plot_shared("progress", "Progress of the trial", NULL) +
    scale_x_continuous(limits = c(0, 4.6), breaks = 0:4)
) / plot_shared("other", "Evidence and pace", x_lab_beta) +
  plot_layout(heights = c(1, 7), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

save_pdf_svg(fig_solo_group, "lockstep-pace-solo-group", width = 17.8, height = 8)
