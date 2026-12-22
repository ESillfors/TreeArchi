<p align="center">
  <img src="man/figures/logo.png" width="450">
</p>

# TreeArchi

TreeArchi is an R package for analysing tree architectural trait relationships using size-controlled linear mixed-effects models.

The package provides a reproducible workflow for model fitting, backward BIC selection, nonlinear and interaction modelling, local marginal effect estimation, diagnostic evaluation, and publication-ready visualisations.

TreeArchi was developed for terrestrial laser scanning (TLS)-derived tree architectural traits, but the workflow can be applied to other datasets containing continuous structural variables.

---

## Features

- Joint exploration of trait distributions, correlations and PCA
- Size-controlled linear mixed-effects models
- Independent backward BIC with optional strong hierarchy
- Quadratic effects
- Two-way interaction effects
- Local marginal effect estimation
- Stability under repeated subsampling
- Extended model diagnostics
- Local effect lineplots
- Group-specific analyses
- Height–DBH shift grouping
- Sensitivity analyses
- Organized output folders

---

## Installation

```r
# install.packages("remotes")
remotes::install_github("ESillfors/TreeArchi", ref = "TreeArchi-v0.2.0", build_vignettes = TRUE)
```

---

## Data input format

TreeArchi expects a tabular dataset in **CSV** format.

- Both **comma-separated (`.csv`)** and **semicolon-separated (`;`)** CSV files are supported. The separator is detected automatically.
- The first row must contain column names.
- Each row represents one observation (e.g. one tree).

### Required variables for modelling

| Argument | Description | Expected type |
|----------|-------------|---------------|
| `response_var` | Response variable | Numeric |
| `forced_var` | Predictor that is always retained in the model | Numeric |
| `predictor_vars` | Candidate predictor variables | Numeric |
| `random_effect_var` | Grouping variable for the random effect | Character or factor |
| `id_col` | Unique observation identifier | Character or integer |

TreeArchi does **not** require predefined trait names. The variables supplied to `response_var`, `forced_var`, `predictor_vars`, `random_effect_var`, and `id_col` can have any names, provided they match the corresponding column names in the input dataset exactly.

Rows containing missing values in the selected variables are removed automatically before model fitting.

---

## Data setup

Optional setup validates a comma or semicolon CSV and saves the command,
data and summaries in a new folder under `out_base`. Use a single point or
comma as the decimal separator. Quote decimal commas in comma-separated files.
Thousands separators are unsupported.

```r
library(TreeArchi)
data_path <- "path/to/your/data.csv"
out_base <- "path/to/output/folder"
setup <- setup_treearchi_data(
  data_path, out_base,
  traits = c("projected_area_m2", "tree_vol_m3", "tree_height_m",
             "alpha_volume_m3", "csh_raw", "branch_len"),
  log_vars = c("projected_area_m2", "tree_vol_m3", "tree_height_m",
               "alpha_volume_m3", "csh_raw", "branch_len"),
  labels = c(projected_area_m2 = "Projected crown area (m²)",
             tree_vol_m3 = "Tree volume (m³)", tree_height_m = "Tree height (m)",
             alpha_volume_m3 = "Alpha volume (m³)", csh_raw = "Crown start height (m)",
             branch_len = "Total branch length (m)"),
  id_col = "tls_id"
)

catalogue <- setup_treearchi_data(data_path, out_base, preset = "amazonface")
selected <- setup_treearchi_data(
  data_path, out_base, preset = "amazonface",
  traits = c("dbh_m", "tree_height_m", "tree_vol_m3", "sba_degrees")
)

if (interactive()) setup <- select_treearchi_data()
```

Manual traits default to their column names and no logs. Partial named labels
override individual defaults. Pass `labels = NULL` or `log_vars = NULL` to
disable preset labels or logs. Existing models read the CSV independently and ignore setup log settings.
They use `metric_vars_allow` and may shift non-positive values before taking logs.
Setup rejects these values for log traits and retains incomplete rows.

To install the development guide and open it, run

```r
remotes::install_github(
  "ESillfors/TreeArchi",
  ref = "TreeArchi-v0.2.0",
  build_vignettes = TRUE
)
vignette("treearchi-workflow", package = "TreeArchi")
```

## Decision 1 — data overview and trait selection

```r
d1 <- run_treearchi_trait_selection(setup, response = "projected_area_m2")
d1$candidates$table
```

`Decision_1.pdf` shows response densities, correlations on the analysis
scale, PCA bars and circles up to 80% cumulative variance, and the proposed
starting set. Set `pca_traits`, `density_traits` or `pca_cumulative` to change
the views. Additional plots are available with `plot_treearchi_distributions()`,
`plot_treearchi_pca()` and `plot_treearchi_pca3d()`.

Keep a broad starting set. Declare calculations with `derived_from`.
Exact linear dependencies and known calculations restrict the starting set.
Correlation strength alone does not. The AmazonFACE preset gives priority
to height and crown start over crown depth if all three are present.
Review the choice with your biological knowledge. To repeat the analysis,
pass a revised vector of traits including the response to the same setup.

## Decision 2 — size controls

```r
run_treearchi_decision2(setup, "tree_vol_m3", c("tree_height_m", "alpha_volume_m3"))
```

The one-page PDF records the size control and candidate dimensions.
Selection determines which candidates remain in the final model.

## Basic workflow

Before running the analysis, you normally only need to modify the following arguments:

- `data_path`
- `out_base`
- `response_var`
- `forced_var`
- `predictor_vars`

The remaining arguments have sensible default values but can be changed if required. For example, the default random effect is `genus`, but any grouping variable can be supplied through `random_effect_var`. Likewise, the default observation ID is `tls_id`, but any unique identifier column can be used via `id_col`.

```r
library(TreeArchi)

data_path <- "path/to/your/data.csv"
out_base  <- "path/to/output/folder"

res <- run_treearchi_mlr(
  data_path = data_path,
  out_base = out_base,
  response_var = "projected_area_m2",
  forced_var = "tree_vol_m3",
  predictor_vars = c(
    "tree_height_m",
    "alpha_volume_m3",
    "csh_raw",
    "branch_len"
  ),
  random_effect_var = "genus",
  id_col = "tls_id",
  analysis_tag = "BASIC_MLR"
)
```

The default search drops the term whose removal reduces BIC most, until
no further reduction is possible. Only the forced size term must remain.
Set `hierarchy = "strong"` to protect the parents of interactions and
squares. Use a larger `beam_width` and `bic_window` for sensitivity checks.
Intervals and p-values are conditional on the selected model.

Use `run_treearchi_subsampling()` to repeat selection on random subsets.
Each draw compares three refits on the same observations. See
`?plot_treearchi_surface3d` for interactive prediction and effect views.

## Group comparison

Use the selected terms from the main fit. Group comparisons refit those terms without a new search. The
example allows the forced size slope to vary across plots.

```r
selected <- res$model_result$selected$terms
comparison <- run_treearchi_group_mlr(
  data_path, out_base,
  response_var = "projected_area_m2", group_var = "plot",
  selected_terms = selected, group_slopes = "tree_vol_m3",
  lmh_within_group = FALSE
)
comparison$group_tests
comparison$group_differences
```

By default, group-specific profiles use within-group tertile means, which
mix differences in relationships with differences in size distributions.
Setting `lmh_within_group = FALSE` uses pooled levels throughout. Differences
from the equally weighted group mean always use pooled levels. Each table
flags cells with fewer than three trees. Group tests use Satterthwaite
F-tests with `lmerTest` and likelihood-ratio tests when it is unavailable.

Group-specific squares and interactions belong in `group_extra_terms`.
Each must already occur in the selected model, with the corresponding
predictors included in `group_slopes`.

---

## Height–DBH shift groups

TreeArchi can classify trees according to whether they are shorter or taller than expected for their DBH.

```r
dat <- read.csv("path/to/your/data.csv")

dat <- make_treearchi_shift_groups(
  dat,
  height_var = "tree_height_m",
  dbh_var = "dbh_m",
  mode = "binary"
)

table(dat$height_dbh_shift_group, useNA = "ifany")
```

Available modes:

- `"binary"`: creates two groups, `shorter` and `taller`
- `"three_class"`: creates three groups, `shorter`, `expected`, and `taller`
- `"extreme"`: creates two groups, `shorter` and `taller`, while trees close to the expected height–DBH relationship are set to `NA`

The resulting group variable can be used in `run_treearchi_group_mlr()`.

---

## Sensitivity analysis

TreeArchi includes a sensitivity framework for evaluating how trimming selected observations influences local marginal effects and interaction patterns.

```r
run_treearchi_sensitivity(
  data_path = data_path,
  out_base = out_base,
  response_var = "projected_area_m2",
  group_var = "plot",
  predictor_vars = c(
    "tree_height_m",
    "alpha_volume_m3",
    "csh_raw",
    "branch_len",
    "tree_vol_m3"
  ),
  selected_terms = selected, group_slopes = "tree_vol_m3",
  trim_vars = c("branch_len", "csh_raw"),
  trim_props = c(0, 0.10, 0.20, 0.30),
  trim_tails = c("lower", "upper"),
  random_effect_var = "genus",
  id_col = "tls_id",
  analysis_tag = "SENSITIVITY"
)
```

---

For a retained interaction, `plot_treearchi_sensitivity_gradient()` draws
one profile or exports every matching combination with a figure index.
Use the collected effects directly. The gradient does not rank scenarios.

## Reproduce the AmazonFACE revision

Install the development version with the vignette. From the repository
root, supply the corrected 270-tree CSV and an output path outside the
checkout. The numeric identifiers are in `id`, tree labels in `tls_id` and
plot membership in `plot`.

```r
Sys.setenv(TREEARCHI_DATA = "path/to/corrected_data.csv",
           TREEARCHI_OUT = "path/to/revision_results")
source("analysis/amazonface_revision.R")
```

The script verifies the two corrected heights and the identity of the
singleton genus, then records the MD5, R session and model input. It fits
the main model, the same analysis without crown size and a plot comparison.
`RUN_SUMMARY.csv` records N, BIC and terms. The two sets of local effects
are aligned in `COMPARE_WITH_WITHOUT_CROWN_SIZE.csv`.

To compare with the historical model, set `TREEARCHI_MASTER_CSV` to a
one-row CSV containing `n`, `bic` and `selected_terms` separated by
` + `. Use the same input, complete cases, transformations and genus
assignment. The historical interaction-plus-quadratic variant needs
`tree_vol_m3` last in its predictor vector as well as forced. The script
compares interaction names in either order and checks BIC to 1e-6.

**TODO 5a.** Keep `run_height_dbh` disabled for manuscript runs until
`reference/height_dbh_groups.R` is available. The current helper uses a
global regression. The manuscript requires hierarchical grouping and a
tree-by-tree comparison with the published groups before that step can
be verified.

## Output structure

Each default main run has six files. `model_info.csv` records N, BIC, terms,
search settings and each variable's transformation. `model_summary.txt`
and `fixed_effects.csv` describe the fit. `local_effects.csv` and
`local_effects.png` show local slopes with 95% intervals and cell counts.
`diagnostics.png` contains four panels. Set `fig_format = "pdf"` for PDF
figures or `audit = TRUE` to add detailed fit records under `audit/`.

## Main functions

```r
run_treearchi_mlr()
run_treearchi_group_mlr()
run_treearchi_sensitivity()
plot_treearchi_sensitivity_gradient()
make_treearchi_shift_groups()
collect_treearchi_sensitivity_effects()
select_treearchi_sensitivity_top_cases()
select_treearchi_convergence_cases()
```

---

## Status

TreeArchi is under active development and is currently intended for research workflows involving TLS-derived tree architectural traits, structural ecology, and size-controlled trait relationship modelling.

---

## Citation

If you use TreeArchi in scientific work, please cite the accompanying manuscript once available.
