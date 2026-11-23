# =============================================================================
# Shared look for the stage-04 paper figures
# -----------------------------------------------------------------------------
# Chrome comes from the repository-wide common_theme.R (theme_winter) when it
# exists, otherwise plain theme_bw(). The IRR colour scales below are kept warm
# (deeper cut = more "danger"); scenario types use cool categorical hues.
# =============================================================================

library(ggplot2)

if (file.exists("../../common_theme.R")) {
    source("../../common_theme.R")
} else {
    common_theme <- theme_bw()
    theme_winter <- function(base_size = 11, ...) theme_bw(base_size = base_size)
}

# warm sequential for funding-cut severity
PAPER_WARM_LOW  <- "#fdd0a2"
PAPER_WARM_HIGH <- "#a63603"

# cool categorical hues 
PAPER_COLORS <- c(prep = "#008300", art = "#2a78d6", both = "#4a3aa7")
PAPER_GREY   <- "grey40"      # reference lines / baseline
PAPER_ACCENT <- "#4a3aa7"     # box + median marker on the surface

# Incidence-rate-ratio surface: pale to deep warm, anchored at IRR = 1.
paper_fill_scale <- function(name, limits = NULL) {
    scale_fill_gradientn(colours = c("#ffffcc", "#fed976", "#fd8d3c", "#e31a1c", "#800026"),
                         name = name, limits = limits)
}

theme_paper <- function(base_size = 12) theme_winter(base_size)

# Save PNG (300 dpi) and PDF with the same basename.
save_paper_figure <- function(p, file_stub, width, height) {
    for (ext in c("png", "pdf"))
        ggsave(paste0(file_stub, ".", ext), p, width = width, height = height,
               units = "in", dpi = 300)
}
