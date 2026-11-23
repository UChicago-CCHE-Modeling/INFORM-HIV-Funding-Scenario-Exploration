# 04 — Cost Mapping

Translates ART/PrEP government **funding reductions** into intervention coverage,
queries the stage-03 surrogate for the resulting HIV incidence, and produces the
cost-mapped figures and scenario table for the paper. This is a downstream
consumer of stage 03: it does not re-fit or re-define the surrogate, it loads the
saved bundle and calls its prediction helpers.

## Method

1. **Cost model.** Unit costs (2018 → 2025 inflation-adjusted), MSM population
   shares, and 2022/2025 government funding levels are combined into baseline ART
   and PrEP spending for the MSM population, and a per-person cost-to-coverage
   mapping (`proportion_to_dollar_reduction()`).
2. **Funding grid.** A 101 × 101 grid of ART × PrEP funding-reduction fractions is
   mapped to coverage proportions, then to the surrogate's native `(art, prep)`
   intervention inputs.
3. **Surrogate query.** The stage-03 composite incidence surrogate is evaluated
   over the grid, giving mean incidence, incidence risk ratio (IRR), and relative
   change vs. the no-cut baseline, each with a 95% posterior predictive interval.
4. **Outputs.** The pipeline produces three main-text outputs: the two-panel
   forest plot (`forest_incidence_risk_ratio_funding`), the combined ribbon +
   heatmap panel (`incidence_ribbon_heatmap_panel`), and the scenario table
   (`funding_scenarios_table`). A second set of scripts exports the surrogate-only
   IRR surface over the coverage-reduction domain and the incidence trajectories,
   and plots the response-surface figures (see "Response-surface figures" below).

The reported outcome is the year-10 tick of the surrogate trajectory, consistent
with the original cost-mapping analysis.

### Incidence risk ratio and common random numbers

The incidence risk ratio (IRR) is `scenario_incidence / baseline_incidence`.
Drawing the numerator and denominator from **independent** surrogate predictive
samples gives the ratio a noise floor of roughly ±2%: even the self-ratio at the
no-cut baseline `(0, 0)` — which must equal 1 — spreads over about `[0.98, 1.02]`.
For scenarios whose true effect is small (modest PrEP funding cuts, which map to
only a few percent coverage reduction because most PrEP financing is private),
that noise exceeds the effect, so the 90% interval spuriously crosses below 1
even though the mean IRR is monotonically above 1.

`R/irr_common_random_numbers.R` (`compute_scenario_draws_crn()`) fixes this with
**common random numbers**: within each checkpoint the baseline and scenario
predictions reuse the same standard-normal draws, so shared predictive noise
cancels in the ratio. The `(0, 0)` self-ratio then collapses to exactly 1 and
the intervals reflect only genuine scenario-vs-baseline differences (the mean
IRR is unchanged). A single flag, `USE_COMMON_RANDOM_NUMBERS` in
`run_cost_mapping.R`, toggles this on/off for **both** the forest figure and the
scenario table so the two stay consistent; set it to `FALSE` to reproduce the
classic independent-draw intervals.

One function, `compute_scenario_draws_crn()`, produces everything both the
figure and the table need for a set of scenarios: the per-draw absolute
incidence, the incidence risk ratio, and the shared baseline incidence draws
(so the absolute increase, `scenario - baseline`, is sample-matched). Passing
`tick = NULL` averages each quantity over the trajectory horizon (the forest
convention); passing an integer tick uses that single reporting tick (the
table convention).

### Figure 1 and Table 1: use vs. funding reduction

Both the main-text forest figure and the scenario table are split into two
parts on the same 10/25/40% levels, to make the cost-model dampening explicit:

- **Intervention use reduction** — the labelled percentage *is* the coverage
  reduction fed to the surrogate (no cost mapping).
- **Government funding reduction** — the labelled percentage is a *funding*
  reduction, mapped to a (smaller) coverage reduction via the cost model before
  the surrogate query.

The figure shows these as panels (A) and (B); the table stacks them as two
grouped blocks sharing a single baseline row. A given percentage funding
reduction yields a smaller incidence increase than the same percentage use
reduction because a funding cut of fraction `d` lowers coverage by only
`d * (P_baseline - gamma) / P_baseline` (PrEP has the larger private/gamma
share, so its funding cuts barely move coverage).

## Contents

Parameters, reusable functions, and the run script are separated:

### `script/`
- **`run_cost_mapping.R`** — the script you run. Loads
  `../../03_intervention_scenario_surrogate/output/surrogate.Rdata`, then calls
  the functions in `R/` in order: assemble parameters, predict the incidence
  surface, map funding reductions to coverage outcomes, and write the three
  main-text outputs (forest plot, ribbon + heatmap panel, scenario table). Run it
  with `script/` as the working directory:

  ```sh
  cd 04_cost_mapping/script
  Rscript run_cost_mapping.R
  ```

  Requires `ggplot2`, `data.table`, `hetGP` (so `predict()` dispatches on the
  stored surrogate models), `viridis`, `dplyr`, `tidyr`, `shadowtext`, and
  `kableExtra`. Run stage 03 first so `surrogate.Rdata` exists.

- **`export_coverage_grid.R`** — surrogate-only IRR surface over the
  coverage-reduction domain (`r_PrEP`, `r_VS` in [0, 0.75], 101 x 101 nodes, year 10
  and year 5, common random numbers) -> `output/coverage_domain_grid.csv`.
- **`export_incidence_trajectories.R`** — absolute incidence and IRR for years
  0-10 at the reference reductions, the coverage-box corners and (once filled in)
  the median reductions -> `output/reduction_scenario_trajectories.csv`.
- **`plot_response_surfaces.R`** — ggplot2 figures from the two CSVs above
  (see below). Uses `R/theme_paper.R`, which mirrors the styling of stage 03's
  `forest_plot.R`.
- **`export_response_surface_grid.R`** — funding/use-reduction grid ->
  `output/response_surface_grid_full.csv`.

Run order for the response-surface figures (each from `script/`):

```sh
Rscript export_coverage_grid.R
Rscript export_incidence_trajectories.R
Rscript plot_response_surfaces.R
```

### `data/`
- **`cost_params.yml`**
Every raw input parameter (unit costs, populations, government funding,
coverage-model parameters, grid settings), one documented entry per value with a
provenance comment tracing it to the paper where possible. This is the single
place to change a value. Derived quantities are computed in R, not stored here.

- **`figure_inputs.yml`** — summary-level inputs for the response-surface
  figures: the coverage bounding box, median reductions, lower/median/higher other-access
  shares, hypothetical policies S1-S3, and reference reductions. `median_r` is `null` until filled in;
  the median dot/label and median trajectories are omitted meanwhile.

### `script/R/`
Reusable functions, sourced by the scripts:
- **`parameters.R`** — `cost_mapping_params()`, reads `cost_params.yml` and
  computes the derived quantities (population subgroups, MSM funding shares,
  baseline funding and coverage).
- **`cost_model.R`** — funding <-> coverage mapping (`build_funding_scenarios()`,
  `proportion_to_dollar_reduction()`) and iso-budget geometry
  (`create_isobudget_lines()`).
- **`outcomes.R`** — surrogate grid prediction (`predict_incidence_grid()`) and
  posterior predictive intervals (`compute_ppi()`).
- **`irr_common_random_numbers.R`** — `compute_scenario_draws_crn()` (absolute
  incidence, IRR, and shared baseline draws with optional common random numbers)
  and `summarise_draws()` (mean + credible interval per row). See "Incidence
  risk ratio and common random numbers" above. Used by both the forest plot and
  the scenario table.
- **`theme_paper.R`** — shared theme/palette for the response-surface figures.
- **`plot_heatmap.R`** — contour and discrete tile-matrix heatmaps, plus
  iso-budget line helpers.
- **`plot_forest.R`** — `plot_funding_forest()`, the main-text two-panel forest
  plot of incidence risk ratio: panel (A) by direct intervention-use reduction,
  panel (B) by government funding reduction.
- **`plot_ribbon.R`** — `plot_ribbon_heatmap_panel()`, the combined main-text
  figure: panel A the incidence-risk-ratio trajectory ribbon, panel B the
  government-funding risk-ratio contour heatmap.
- **`table_scenarios.R`** — `create_funding_scenario_table()`, the LaTeX
  scenario table (Table 1): two stacked blocks (use reduction, funding
  reduction) sharing a baseline row, reporting mean incidence, absolute increase
  per 100 p.y., and incidence risk ratio, each with a 95% PPI.

### `output/`
Generated by the scripts in `script/`. The binary figures (`*.png`, `*.pdf`) are
git-ignored (they regenerate from code and churn on every render); the CSVs and
the `.tex` table are the tracked, diffable record of results. Force-add a figure
(`git add -f`) only when its results actually change.

| File | Description |
|------|-------------|
| `forest_incidence_risk_ratio_funding.csv` | mean IRR + 95% CI per panel x scenario x reduction level, with a `crosses_one` flag (tracked) |
| `funding_scenarios_table.csv`              | Table 1 values: mean incidence, absolute increase, IRR (each with 95% PPI) for both blocks (tracked) |
| `incidence_trajectory_ribbon.csv`          | ribbon-panel values: mean + 50%/95% credible bounds per scenario x year (tracked) |
| `forest_incidence_risk_ratio_funding.pdf`/`.png` | main-text two-panel forest plot: (A) intervention use reduction, (B) government funding reduction |
| `incidence_ribbon_heatmap_panel.pdf`/`.png` | main-text combined figure: (A) risk-ratio trajectory ribbons, (B) government-funding risk-ratio contour heatmap |
| `funding_scenarios_table.tex`                | LaTeX table (Table 1), two stacked blocks in a landscape environment |
| `coverage_domain_grid.csv` | IRR mean + 95% interval over the coverage-reduction domain, year 10 and year 5 (tracked) |
| `reduction_scenario_trajectories.csv` | incidence and IRR by scenario x year (tracked) |
| `IRR_over_coverage_reduction_domain_yr10`/`_yr5` (`.png`/`.pdf`) | IRR surface with the elicited-range bounding box |
| `funding_space_at_median_other_access` (`.png`/`.pdf`) | hypothetical funding space with policies S1-S3 |
| `IRR_vs_prevention_funding_loss_by_Medicaid_loss` (`.png`/`.pdf`) | IRR vs prevention funding loss, one curve per Medicaid loss (0, 0.536, 1.0), one panel per other-access case (lower/median/higher) |
| `incidence_trajectories`, `incidence_trajectories_with_irr` (`.png`/`.pdf`) | absolute incidence (and IRR) over 10 years |
