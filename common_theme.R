# =============================================================================
# common_theme.R -- shared ggplot2 look for every R figure in this repository
# -----------------------------------------------------------------------------
# OPTIONAL. Each script sources this file when it exists (from its script/ folder:
# ../../common_theme.R) and otherwise falls back to a plain ggplot2::theme_bw(), so
# every stage stays self-contained if it is copied out of the repository.
#
# Provides:
#   common_theme   a ggplot2 theme object (add it with `+ common_theme`)
#   theme_winter() the same theme as a function of base_size / base_family
#   paper_pal      scico palette name behind the discrete swatch (change to reskin)
#   pal_cols       7-colour discrete swatch from that palette
#   col_*          named accent / reference colours
# =============================================================================

library(ggplot2)

## One knob for the paper palette. scico palettes are perceptually uniform and
## colourblind-safe; preview with scico::scico_palette_show().
paper_pal <- "bamako"   # warm green -> gold
pal_cols  <- if (requireNamespace("scico", quietly = TRUE)) {
    scico::scico(7, palette = paper_pal)
} else {
    grDevices::colorRampPalette(c("#00404d", "#12726E", "#e5c36b"))(7)
}

col_prior        <- "grey80"    # LHS prior background lines
col_replicate    <- "grey55"    # individual calibrated trajectories
col_mean         <- "#12726E"   # mean trajectory + histogram fill
col_ground_truth <- "#08519C"   # strong blue, high contrast against warm data

theme_winter <- function(base_size = 11, base_family = "sans") {
    theme_bw(base_size = base_size, base_family = base_family) %+replace%
        theme(
            # titles
            plot.title    = element_text(size = base_size + 2, face = "bold",   hjust = 0.5, margin = margin(b = 8)),
            plot.subtitle = element_text(size = base_size,     face = "italic", hjust = 0.5, margin = margin(b = 6)),
            plot.caption  = element_text(size = base_size - 2, hjust = 1,       color = "grey40"),
            # axes
            axis.title    = element_text(size = base_size + 1, face = "bold"),
            axis.title.x  = element_text(margin = margin(t = 6)),
            axis.title.y  = element_text(margin = margin(r = 6), angle = 90),
            axis.text     = element_text(size = base_size),
            axis.ticks    = element_line(color = "#8A7C6C", linewidth = 0.4),
            # legend
            legend.title      = element_text(size = base_size, face = "bold"),
            legend.text       = element_text(size = base_size - 1),
            legend.key.size   = unit(0.9, "lines"),
            legend.position   = "right",
            legend.background = element_blank(),
            legend.key        = element_blank(),
            # panel / grid
            panel.grid.major = element_line(color = "#EDE7DD", linewidth = 0.4),
            panel.grid.minor = element_blank(),
            panel.border     = element_rect(color = "#6B5E50", fill = NA, linewidth = 0.6),
            # facets
            strip.background = element_rect(fill = "#F1EADF", color = "#6B5E50", linewidth = 0.5),
            strip.text       = element_text(size = base_size, face = "bold"),
            # spacing
            plot.margin = margin(10, 10, 10, 10)
        )
}

common_theme <- theme_winter()
