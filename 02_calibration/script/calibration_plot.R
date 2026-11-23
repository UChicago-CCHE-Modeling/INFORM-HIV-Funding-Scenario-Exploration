# =============================================================================
# Calibration summary figure
# -----------------------------------------------------------------------------
# Left half : posterior pairs plot (SBI posterior samples; 2D densities below the
#             diagonal, marginal densities on it).
# Right half: HIV prevalence trajectories -- LHS prior (faint), calibrated replicate
#             trajectories, calibrated means, ground truth -- with the distribution
#             of final-year prevalence as a rotated histogram.
#
# Inputs  (../data/):   proportion_summary.csv, parameters.csv     (LHS prior runs)
#                       calibrated_checkpoint_proportion_summary.csv,
#                       calibrated_checkpoint_parameters.csv       (runs at posterior draws)
#         (../output/): posterior_samples_mean_10000.csv           (from calibration.py)
# Output  (../output/): calibrated_full_panel_hiv_lancet.png
#
# Run calibration.py first, then with script/ as the working directory:
#   cd 02_calibration/script && Rscript calibration_plot.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(ggplot2); library(patchwork)
  library(GGally); library(MASS); library(rlang); library(scico); library(png)
})

# shared look: optional root-level common_theme.R, else plain theme_bw()
if (file.exists("../../common_theme.R")) {
  source("../../common_theme.R")
} else {
  message("../../common_theme.R not found; using ggplot2::theme_bw()")
  common_theme <- theme_bw()
  pal_cols <- scico::scico(7, palette = "bamako")
  col_mean <- "#12726E"
}

data_dir <- "../data"; out_dir <- "../output"
GROUND_TRUTH <- 29.4   # observed HIV prevalence (%) drawn as the reference line

calib_params <- c(
  "transmission.probability.insertive.infected", "prop.casual.sex.acts", "prop.steady.sex.acts",
  "prep.bl.use.prop", "transmission.probability.receptive.infected", "prep.fraction.sd")

# ---- attach a parameter-set id to each simulated instance --------------------
with_param_set <- function(df_sim, params) {
  pm <- params %>% distinct(across(all_of(calib_params))) %>% mutate(param_set = row_number())
  ps <- params %>% left_join(pm, by = calib_params) %>% dplyr::select(instance, param_set)
  df_sim %>% left_join(ps, by = "instance")
}
mean_by_set <- function(d) d %>% group_by(param_set, ycat) %>%
  summarise(mean_prev = mean(mean_hiv_prevalence, na.rm = TRUE), .groups = "drop")

df_lhs  <- with_param_set(fread(file.path(data_dir, "proportion_summary.csv")),
                          fread(file.path(data_dir, "parameters.csv")))
df_post <- with_param_set(fread(file.path(data_dir, "calibrated_checkpoint_proportion_summary.csv")),
                          fread(file.path(data_dir, "calibrated_checkpoint_parameters.csv")))
lhs_means <- mean_by_set(df_lhs)
means     <- mean_by_set(df_post)
posterior_params <- fread(file.path(out_dir, "posterior_samples_mean_10000.csv"))

x_max <- max(df_post$ycat)
last5 <- sort(unique(df_post$ycat)) |> tail(5)
hline_df <- tibble(xstart = min(last5), xend = max(last5))
y_lo <- floor(min(df_lhs$mean_hiv_prevalence, df_post$mean_hiv_prevalence))
y_hi <- ceiling(max(df_lhs$mean_hiv_prevalence, df_post$mean_hiv_prevalence))
df_end <- df_post %>% filter(ycat == x_max)

# ---- right half: trajectories + rotated histogram ----------------------------
p_traj <- ggplot() +
  geom_line(data = lhs_means, aes(ycat, mean_prev, group = param_set, color = "LHS prior"),
            alpha = 0.08, linewidth = 0.6) +
  geom_line(data = df_post, aes(ycat, mean_hiv_prevalence, group = factor(instance),
            color = "Individual calibrated trajectory"), alpha = 0.12, linewidth = 0.6) +
  geom_line(data = means, aes(ycat, mean_prev, group = param_set, color = "Mean calibrated trajectory"),
            alpha = 0.6, linewidth = 0.9) +
  geom_segment(data = hline_df, aes(x = xstart, xend = xend, y = GROUND_TRUTH, yend = GROUND_TRUTH,
               color = "Ground truth"), linewidth = 2, inherit.aes = FALSE) +
  scale_color_manual(name = NULL,
    values = c("LHS prior" = "grey80", "Individual calibrated trajectory" = "grey50",
               "Mean calibrated trajectory" = col_mean, "Ground truth" = "red"),
    guide = guide_legend(override.aes = list(linewidth = c(0.4, 0.5, 1.0, 1.5), alpha = c(0.4, 0.5, 0.8, 1)))) +
  scale_y_continuous(limits = c(y_lo, y_hi), expand = c(0, 0)) +
  scale_x_continuous(limits = c(1, 20), expand = c(0, 0)) +
  labs(x = "Years since start of simulation", y = "Mean HIV Prevalence (%)") +
  common_theme +
  theme(legend.position = c(0.02, 0.98), legend.justification = c("left", "top"),
        legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
        legend.key.width = unit(1.2, "lines"), legend.text = element_text(size = 8),
        legend.margin = margin(3, 6, 3, 4))

p_hist <- ggplot(df_end, aes(y = mean_hiv_prevalence)) +
  geom_histogram(aes(x = after_stat(count)), binwidth = 0.5, fill = col_mean, color = "white",
                 linewidth = 0.2, alpha = 0.8) +
  geom_hline(yintercept = GROUND_TRUTH, color = "red", linewidth = 1) +
  scale_y_continuous(limits = c(y_lo, y_hi), expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Count", y = NULL) +
  common_theme + theme(legend.position = "none")

right_panel <- wrap_plots(p_traj, p_hist, widths = c(4, 1))

# ---- left half: posterior pairs plot ----------------------------------------
# 2D kernel density (clipped to the central 98%) for the lower triangle
lower_kde <- function(data, mapping, n = 300, clip = 0.01, adjust = 2, palette = "tokyo", bins = 6, ...) {
  x <- data[[rlang::as_label(mapping$x)]]; y <- data[[rlang::as_label(mapping$y)]]
  ok <- complete.cases(x, y); x <- x[ok]; y <- y[ok]
  qx <- quantile(x, c(clip, 1 - clip)); qy <- quantile(y, c(clip, 1 - clip))
  keep <- x >= qx[1] & x <= qx[2] & y >= qy[1] & y <= qy[2]; x <- x[keep]; y <- y[keep]
  hx <- bw.nrd(x) * adjust; hy <- bw.nrd(y) * adjust
  kde <- MASS::kde2d(x, y, n = n, h = c(hx, hy), lims = c(range(x), range(y)))
  d <- expand.grid(x = kde$x, y = kde$y); d$z <- as.vector(kde$z)
  ggplot(d, aes(x, y)) +
    geom_raster(aes(fill = z), interpolate = TRUE) +
    geom_contour(aes(z = z), colour = "black", linewidth = 0.25, bins = bins) +
    scico::scale_fill_scico(palette = palette, direction = -1, na.value = NA) +
    theme_minimal() + theme(panel.grid = element_blank(), axis.title = element_blank())
}

p_pairs <- GGally::ggpairs(
  posterior_params, columns = calib_params,
  diag  = list(continuous = GGally::wrap("densityDiag", alpha = 0.6, fill = pal_cols[2])),
  upper = list(continuous = GGally::wrap("blank")),
  lower = list(continuous = GGally::wrap(lower_kde)),
  columnLabels = c("Transmissibility\ninsertive", "Proportion\ncasual sex", "Proportion\nsteady sex",
                   "PrEP\nuse prop", "Transmissibility\nreceptive", "Serodiscordant\nFraction")) +
  common_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# rasterise the pairs plot so patchwork can place it as a single element
tmp <- tempfile(fileext = ".png")
ggsave(tmp, p_pairs, width = 8, height = 8, dpi = 300, bg = "white")
pairs_raster <- grid::rasterGrob(png::readPNG(tmp), interpolate = TRUE,
                                 width = unit(1, "npc"), height = unit(1, "npc"))

p_full <- wrap_plots(wrap_elements(full = pairs_raster), right_panel, widths = c(4, 4))
ggsave(file.path(out_dir, "calibrated_full_panel_hiv_lancet.png"), p_full,
       width = 9, height = 4, units = "in", dpi = 350, bg = "white")
cat("wrote", file.path(out_dir, "calibrated_full_panel_hiv_lancet.png"), "\n")
