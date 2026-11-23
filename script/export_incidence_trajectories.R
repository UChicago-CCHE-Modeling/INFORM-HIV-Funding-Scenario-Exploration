# =============================================================================
# Absolute-incidence trajectories (years 0-10) for the reduction scenarios
# =============================================================================
# Input  (../data/figure_inputs.yml): coverage_box, median_r, reference_reductions
# Output (../output/): reduction_scenario_trajectories.csv
#   one row per scenario x year with mean and 2.5/97.5% quantiles of absolute
#   incidence (per 100 PY) and of the IRR vs the (0,0) baseline.
# Scenarios: baseline (0,0); round-number reference reductions (PrEP only, VS only,
# both at each level); "both" at the lower and upper coverage_box bounds; and, once
# median_r is filled in, the median PrEP component (r_prep, 0), ART component
# (0, r_vs) and both (r_prep, r_vs).
# Same seed and common random numbers as export_coverage_grid.R, so year 10
# (row 11) and year 5 (row 6) agree with the grid.
#
# Run with script/ as the working directory:
#   cd 04_cost_mapping/script && Rscript export_incidence_trajectories.R
# =============================================================================

library(data.table)
library(hetGP)
load("../../03_intervention_scenario_surrogate/output/surrogate.Rdata")
source("R/parameters.R")
source("R/irr_common_random_numbers.R")
p   <- cost_mapping_params()
inp <- yaml::read_yaml("../data/figure_inputs.yml")

# ---- scenario list ----------------------------------------------------------
ref <- rbindlist(lapply(unlist(inp$reference_reductions), function(x) data.table(
  point  = paste0(c("ref_vs_", "ref_prep_", "ref_both_"), round(100 * x)),
  r_prep = c(0, x, x), r_vs = c(x, 0, x))))
box <- data.table(point = c("box_low", "box_high"),
                  r_prep = unlist(inp$coverage_box$r_prep),
                  r_vs   = unlist(inp$coverage_box$r_vs))
pts <- rbind(ref, box)
mp <- inp$median_r$r_prep; mv <- inp$median_r$r_vs
if (!is.null(mp) && !is.null(mv)) {
  pts <- rbind(pts, data.table(point = c("median_prep", "median_art", "median_both"),
                               r_prep = c(mp, 0, mp), r_vs = c(0, mv, mv)))
} else message("median_r not set in figure_inputs.yml: median scenarios omitted")
stopifnot(all(pts$r_prep <= 0.75), all(pts$r_vs <= 0.75))

# ---- surrogate draws --------------------------------------------------------
set.seed(0)
d <- compute_scenario_trajectory_draws_crn(cbind(-pts$r_vs, -pts$r_prep), gp_incidence_fit,
                                           n_samples_per_checkpoint = p$n_samples_per_checkpoint,
                                           common_random_numbers = TRUE)
years <- seq_len(nrow(d$incidence[[1]])) - 1L
stopifnot(length(years) == 11L)

summ <- function(M, nm) {
  out <- data.table(rowMeans(M), apply(M, 1, quantile, 0.025), apply(M, 1, quantile, 0.975))
  setnames(out, paste0(nm, c("_mean", "_lo", "_hi")))
  out
}
base <- d$incidence[[1]] - d$diff[[1]]   # surrogate (0,0) incidence draws, shared under CRN
rows <- list(data.table(point = "baseline", r_prep = 0, r_vs = 0, year = years,
                        summ(base, "inc"), irr_mean = 1, irr_lo = 1, irr_hi = 1))
for (k in seq_len(nrow(pts)))
  rows[[k + 1]] <- data.table(pts[k], year = years, summ(d$incidence[[k]], "inc"), summ(d$irr[[k]], "irr"))
out <- rbindlist(rows)
fwrite(out, "../output/reduction_scenario_trajectories.csv")
cat("wrote reduction_scenario_trajectories.csv:", nrow(out), "rows\n")
