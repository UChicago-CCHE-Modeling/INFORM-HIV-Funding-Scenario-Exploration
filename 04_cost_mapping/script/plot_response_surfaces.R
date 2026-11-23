# =============================================================================
# Response-surface and trajectory figures for the paper
# =============================================================================
# R port of the stage-05 Python figures (clean variants, no titles/footnotes).
# Inputs  (../output/): coverage_domain_grid.csv      (export_coverage_grid.R)
#                       reduction_scenario_trajectories.csv (export_incidence_trajectories.R)
#         (../data/):   figure_inputs.yml
# Outputs (../output/):
#   IRR_over_coverage_reduction_domain_yr10.{png,pdf}   IRR surface, year 10, bounding box
#   IRR_over_coverage_reduction_domain_yr5.{png,pdf}    same at year 5
#   funding_space_at_median_other_access.{png,pdf}      hypothetical funding space
#   IRR_vs_prevention_funding_loss_by_Medicaid_loss.{png,pdf}  IRR curves by Medicaid loss, 3 other-access cases
#   incidence_trajectories.{png,pdf}                    absolute incidence over 10 years
#   incidence_trajectories_with_irr.{png,pdf}           same + IRR panel
#
# Run with script/ as the working directory (after the two export scripts):
#   cd 04_cost_mapping/script && Rscript plot_response_surfaces.R
# =============================================================================

library(data.table)
library(ggplot2)
source("R/theme_paper.R")

out_dir <- "../output"
inp  <- yaml::read_yaml("../data/figure_inputs.yml")
grid <- fread(file.path(out_dir, "coverage_domain_grid.csv"))

# ---- helpers ----------------------------------------------------------------
# surface for one horizon as list(x = r_prep axis, y = r_vs axis, z = matrix[y, x])
get_surface <- function(when_, col = "mean") {
    g <- grid[when == when_][order(r_art, r_prep)]
    x <- sort(unique(g$r_prep)); y <- sort(unique(g$r_art))
    list(x = x, y = y, z = matrix(g[[col]], nrow = length(y), ncol = length(x), byrow = TRUE))
}
# bilinear interpolation on the regular grid (NA outside the support)
bilinear <- function(s, xq, yq) {
    ix <- findInterval(xq, s$x, rightmost.closed = TRUE)
    iy <- findInterval(yq, s$y, rightmost.closed = TRUE)
    ok <- xq >= min(s$x) & xq <= max(s$x) & yq >= min(s$y) & yq <= max(s$y)
    ix <- pmin(ix, length(s$x) - 1); iy <- pmin(iy, length(s$y) - 1)
    tx <- (xq - s$x[ix]) / (s$x[ix + 1] - s$x[ix])
    ty <- (yq - s$y[iy]) / (s$y[iy + 1] - s$y[iy])
    z <- s$z[cbind(iy, ix)] * (1 - tx) * (1 - ty) + s$z[cbind(iy, ix + 1)] * tx * (1 - ty) +
         s$z[cbind(iy + 1, ix)] * (1 - tx) * ty + s$z[cbind(iy + 1, ix + 1)] * tx * ty
    ifelse(ok, z, NA_real_)
}
# one label position per contour level (midpoint of the longest line)
contour_labels <- function(x, y, z, levels) {
    rbindlist(lapply(levels, function(l) {
        cl <- contourLines(x, y, t(z), levels = l)
        if (!length(cl)) return(NULL)
        k <- cl[[which.max(vapply(cl, function(c) length(c$x), 1L))]]
        m <- ceiling(length(k$x) / 2)
        data.table(x = k$x[m], y = k$y[m], label = sprintf("%.1f", l))
    }))
}
# colored surface + contour lines + contour labels
surface_layers <- function(x, y, z, levels, zlim) {
    d <- CJ(y = y, x = x); d[, z := as.vector(t(z))]
    lab <- contour_labels(x, y, z, levels)
    list(geom_raster(data = d, aes(x, y, fill = z), interpolate = TRUE),
         geom_contour(data = d, aes(x, y, z = z), breaks = levels, colour = "#444444", linewidth = 0.3),
         geom_label(data = lab, aes(x, y, label = label), size = 2.8, linewidth = 0,
                    fill = alpha("white", 0.55), label.padding = unit(0.08, "lines")),
         paper_fill_scale("IRR", limits = zlim))
}

# ---- 1/2. IRR surface over the coverage-reduction domain ---------------------
box <- inp$coverage_box
mp <- inp$median_r$r_prep; mv <- inp$median_r$r_vs
has_median <- !is.null(mp) && !is.null(mv)

plot_domain <- function(when_, horizon_label, step, file_stub) {
    s <- get_surface(when_); zmax <- max(s$z)
    lev <- seq(1.2, zmax, by = step)
    p <- ggplot() +
        surface_layers(s$x, s$y, s$z, lev, c(1, zmax)) +
        annotate("rect", xmin = box$r_prep[[1]], xmax = box$r_prep[[2]],
                 ymin = box$r_vs[[1]], ymax = box$r_vs[[2]],
                 fill = NA, colour = PAPER_ACCENT, linewidth = 1) +
        coord_fixed(xlim = c(0, 0.75), ylim = c(0, 0.75), expand = FALSE) +
        labs(x = expression("Proportional reduction in PrEP use  (" * r[PrEP] * ")"),
             y = expression(atop("Proportional reduction in viral suppression",
                            "(" * r[VS] * "; ART adherence as proxy)"))) +
        guides(fill = guide_colourbar(title = paste0("Incidence rate ratio\nvs. baseline, ", horizon_label))) +
        theme_paper() + theme(panel.grid = element_blank())
    if (has_median) {
        irr <- bilinear(s, mp, mv)
        p <- p +
            annotate("point", x = mp, y = mv, size = 4, shape = 21, fill = PAPER_ACCENT,
                     colour = "white", stroke = 1.2) +
            annotate("label", x = mp + 0.10, y = 0.058, hjust = 0, size = 3.8, parse = TRUE,
                     colour = PAPER_ACCENT, fill = alpha("white", 0.5), linewidth = 0,
                     label = sprintf('atop(bold("median ")~bold(r)[bold(PrEP)]*bold(", ")*bold(r)[bold(VS)], bold("IRR %.2f"))', irr)) +
            annotate("segment", x = mp, y = mv, xend = mp + 0.10, yend = 0.058, colour = PAPER_ACCENT)
    }
    save_paper_figure(p, file.path(out_dir, file_stub), width = 8.4, height = 6.2)
}
plot_domain("final", "final year", 0.3, "IRR_over_coverage_reduction_domain_yr10")
plot_domain("year5", "year 5",     0.2, "IRR_over_coverage_reduction_domain_yr5")

# ---- 3. Hypothetical funding space at the median other-access shares --------
# Coverage reduction r = Delta * (1 - gamma); the surface is the year-10 grid
# re-expressed on (Delta_prevention, Delta_Medicaid) in [0, 1].
gp <- inp$other_access$median$gamma_prep; ga <- inp$other_access$median$gamma_art
s <- get_surface("final")
dx <- seq(0, 1, length.out = 101)
dd <- CJ(dm = dx, dp = dx)
dd[, z := bilinear(s, dp * (1 - gp), dm * (1 - ga))]
zmat <- matrix(dd$z, nrow = 101, ncol = 101, byrow = TRUE)
zmax <- max(dd$z, na.rm = TRUE)
lev  <- seq(1.1, zmax, by = 0.2)

pol <- rbindlist(lapply(names(inp$policies), function(k)
    data.table(policy = k, dp = inp$policies[[k]][[1]], dm = inp$policies[[k]][[2]])))
pol[, irr := bilinear(s, dp * (1 - gp), dm * (1 - ga))]
message("funding-space policy IRRs (grid interpolation; expected S1 1.19, S2 1.35, S3 1.57):")
print(pol[, .(policy, irr = round(irr, 3))])

p_fs <- ggplot() +
    surface_layers(dx, dx, zmat, lev, c(1, zmax)) +
    geom_point(data = pol, aes(dp, dm), shape = 22, size = 4, fill = PAPER_ACCENT,
               colour = "white", stroke = 1) +
    geom_text(data = pol, aes(dp + 0.02, dm + 0.035, label = policy), colour = PAPER_ACCENT,
              fontface = "bold", size = 4.5, hjust = 0) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    labs(x = expression("Hypothetical reduction in prevention funding reaching Chicago (" * Delta[prevention] * ")"),
         y = expression(atop("Hypothetical loss of Medicaid coverage among",
                            "people in HIV care  (" * Delta[Medicaid] * ")"))) +
    guides(fill = guide_colourbar(title = "Incidence rate ratio\nvs. baseline, final year")) +
    theme_paper() + theme(panel.grid = element_blank())
save_paper_figure(p_fs, file.path(out_dir, "funding_space_at_median_other_access"), width = 8.4, height = 6.2)

# ---- 3b. IRR vs prevention funding loss, by Medicaid coverage loss ----------
# One panel per other-access case (lower / median / higher). Within a panel, one
# curve per hypothetical Medicaid loss with its 95% band; S1-S3 mark the policies.
surf <- lapply(c(mean = "mean", lower = "lower", upper = "upper"), function(cl) get_surface("final", cl))
cases <- c(lower = "Lower", median = "Median", higher = "Higher")
case_lab <- vapply(names(cases), function(k) {
    g <- inp$other_access[[k]]
    sprintf('atop(bold("%s other-access share"), gamma[PrEP]*" = %.2f,  "*gamma[ART]*" = %.2f")',
            cases[[k]], g$gamma_prep, g$gamma_art)
}, "")
dm_levels <- c(0, 0.536, 1)
xs <- seq(0, 1, length.out = 101)
sl <- rbindlist(lapply(names(cases), function(k) {
    g <- inp$other_access[[k]]
    rbindlist(lapply(dm_levels, function(dm) {
        rp <- xs * (1 - g$gamma_prep); rv <- rep(dm * (1 - g$gamma_art), length(xs))
        data.table(case = case_lab[[k]], dm = dm, x = xs,
                   mean = bilinear(surf$mean, rp, rv), lower = bilinear(surf$lower, rp, rv),
                   upper = bilinear(surf$upper, rp, rv))
    }))
}))
sl[, case := factor(case, levels = case_lab)]
sl[, dm_f := factor(dm, levels = dm_levels)]
pol_sl <- rbindlist(lapply(names(cases), function(k) {
    g <- inp$other_access[[k]]
    pol[, .(case = case_lab[[k]], policy, x = dp, dm,
            irr = bilinear(surf$mean, dp * (1 - g$gamma_prep), dm * (1 - g$gamma_art)))]
}))
pol_sl[, case := factor(case, levels = case_lab)]
# S2/S3 sit on the 0.536 curve, S1 on the 0 curve; keep only policies on a plotted level
pol_sl <- pol_sl[dm %in% dm_levels]
dm_cols <- c("0" = "#4a90b8", "0.536" = "#d17a33", "1" = "#6a3d8f")
dm_lab  <- expression(Delta[Medicaid]*" = 0", Delta[Medicaid]*" = 0.536  (S2 level)", Delta[Medicaid]*" = 1.00")

p_sl <- ggplot(sl, aes(x, mean, colour = dm_f, fill = dm_f, linetype = dm_f)) +
    geom_hline(yintercept = 1.1, linetype = "dotted", colour = "grey30", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 1) +
    geom_point(data = pol_sl, aes(x, irr), inherit.aes = FALSE, shape = 22, size = 3,
               fill = PAPER_ACCENT, colour = "white", stroke = 0.8) +
    geom_text(data = pol_sl, aes(x + 0.025, irr + 0.04, label = policy), inherit.aes = FALSE,
              colour = PAPER_ACCENT, fontface = "bold", size = 3.4, hjust = 0) +
    annotate("text", x = 0.99, y = 1.14, label = "10% increase", hjust = 1, size = 2.8) +
    facet_wrap(~case, nrow = 1, labeller = label_parsed) +
    scale_colour_manual(values = dm_cols, labels = dm_lab, name = NULL) +
    scale_fill_manual(values = dm_cols) +
    scale_linetype_manual(values = c("0" = "solid", "0.536" = "solid", "1" = "dashed"),
                          labels = dm_lab, name = NULL) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = 0.01)) +
    labs(x = expression("Hypothetical prevention funding loss  (" * Delta[prevention] * ")"),
         y = "Incidence rate ratio, final year") +
    theme_paper() + theme(legend.position = "bottom", legend.key.width = unit(1.6, "lines"),
                          panel.spacing.x = unit(1, "lines"))
save_paper_figure(p_sl, file.path(out_dir, "IRR_vs_prevention_funding_loss_by_Medicaid_loss"),
                  width = 12, height = 4.8)

# ---- 4. Incidence trajectories ----------------------------------------------
tr <- fread(file.path(out_dir, "reduction_scenario_trajectories.csv"))
series <- data.table(
    point = c("baseline", "median_prep", "median_art", "median_both", "box_low", "box_high"),
    label = c("Baseline (no reduction)", "PrEP component (median)", "ART component (median)",
              "Both (median)", "Both, marginal minima", "Both, marginal maxima"),
    colour = c(PAPER_GREY, PAPER_COLORS[["prep"]], PAPER_COLORS[["art"]], PAPER_COLORS[["both"]],
               "#fd8d3c", PAPER_WARM_HIGH),
    lty = c("dashed", "solid", "solid", "solid", "solid", "solid"))
# the marginal-minima/maxima series stand in until the median scenarios exist
series <- series[if (has_median) !point %in% c("box_low", "box_high") else !grepl("^median", point)]
tr <- merge(tr, series, by = "point")
tr[, label := factor(label, levels = series$label)]
cols <- setNames(series$colour, series$label); ltys <- setNames(series$lty, series$label)

draw_traj <- function(q, ylab) {
    d <- tr
    ggplot(tr, aes(year, get(paste0(q, "_mean")), colour = label, linetype = label)) +
        geom_ribbon(data = d, aes(ymin = get(paste0(q, "_lo")), ymax = get(paste0(q, "_hi")),
                                  fill = label), alpha = 0.13, colour = NA, show.legend = FALSE) +
        geom_line(linewidth = 0.9) +
        scale_colour_manual(values = cols, name = NULL) +
        scale_fill_manual(values = cols) +
        scale_linetype_manual(values = ltys, name = NULL) +
        scale_x_continuous(breaks = seq(0, 10, 2), expand = expansion(mult = c(0, 0.01))) +
        labs(x = "Years since reduction", y = ylab) +
        guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
        theme_paper() +
        theme(legend.position = "bottom", panel.grid.major.x = element_blank())
}
p_inc <- draw_traj("inc", "HIV incidence per 100 person-years") +
    coord_cartesian(ylim = c(2, NA))   # y-axis starts at 2 (data lie above this)
save_paper_figure(p_inc, file.path(out_dir, "incidence_trajectories"), width = 7.2, height = 5)

p_irr <- draw_traj("irr", "Incidence rate ratio vs baseline")
p_both <- patchwork::wrap_plots(p_inc, p_irr, guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
    theme(legend.position = "bottom")
save_paper_figure(p_both, file.path(out_dir, "incidence_trajectories_with_irr"), width = 12, height = 5)
cat("figures written to", out_dir, "\n")
