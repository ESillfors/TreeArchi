<p align="center">
  <img src="man/figures/logo.png" width="450">
</p>

# TreeArchi

TreeArchi is an R package for analysing tree architectural trait relationships using size-controlled linear mixed-effects models.

The package provides a reproducible workflow for model fitting, strong-hierarchy beam search on BIC, nonlinear and interaction modelling, local marginal effect estimation, diagnostic evaluation, and publication-ready visualisations.

TreeArchi was developed for terrestrial laser scanning (TLS)-derived tree architectural traits, but the workflow can be applied to other datasets containing continuous structural variables.

---

## Features

- Joint exploration of trait distributions, correlations and PCA
- Size-controlled linear mixed-effects models
- Strong-hierarchy beam search on BIC
- Quadratic effects
- Two-way interaction effects
- Local marginal effect estimation
- Coefficient plots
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

## Decision 1 — trait selection

Which traits should you include in your analysis? Start with the manual
setup above and explore all its traits together.

```r
d1 <- run_treearchi_trait_selection(setup)
```

Open `Decision_1.pdf` in `d1$out_dir`. Start with the PCA heatmap, then
review the correlation and compatibility matrices and compare the original
and logged densities. The heatmap shows the first eight available components
and more if needed to reach 80% cumulative explained variance.

The last page suggests broad starting sets for general-to-specific modelling.
Pink groups share a strong PCA association and high pairwise correlations.
Choose a representative from each group and keep every other biologically
relevant trait in lilac. Inspect `d1$candidates$checks` for linear dependencies
and strong pairs in each set. Supply known calculations via `derived_from`
or store them in `setup$derived_from` before the run. Each suggestion sets
aside calculated traits when a declared input is present. The full analysis
is unchanged. Supplementary figures remain available in `d1$plots`.

Edit a draft using your knowledge of the traits, then repeat Decision 1
with at least two traits and the same setup.

```r
selected_traits <- d1$candidates$sets[[1]]
d1_alternative <- run_treearchi_trait_selection(
  setup, traits = selected_traits, derived_from = d1$derived_from
)
```

Each run saves the report, four CSV tables and `decision1.rds` in a new
folder. Distributions use each trait's finite observations. Correlations
and PCA use the same complete trees within each run. Compare
`d1$n_complete` with `d1_alternative$n_complete` when changing traits.
For grouped densities, optional Spearman correlations, known mathematical
dependencies and the number of displayed PCs, see
`?run_treearchi_trait_selection`. The previous name
`run_treearchi_decision1()` still works and includes Spearman by default.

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

The search uses maximum likelihood and BIC. Its default beam carries
up to ten improving models within two BIC units of the best model at each
depth. This is a bounded search. It does not evaluate every possible model.
Strong hierarchy retains the main effects of every interaction and squared
term. The forced variable is eligible for interactions and curvature, and
its linear effect stays throughout.

Review `MODEL_FIT_AUDIT.csv`, `BEAM_HISTORY.csv`, `NEAR_BEST_MODELS.csv`
and `SELECTION_CHECK.txt` under `01_model`. Local effects include the
estimate, standard error, 95% delta-method limits and low, medium and high
reference values in the original units. Intervals and p-values are
conditional on the selected model and omit selection uncertainty.

## Group comparison

Use the selected terms from the main fit, or pass its `selected_terms.csv`
path. Group comparisons refit those terms without a new search. The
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

Each `run_treearchi_mlr()` analysis creates a timestamped output folder with the following structure:

```text
01_model/
02_coefficients/
03_local_effects/
04_diagnostics/
05_local_effect_lineplots/
```

| Folder | Contents |
|---|---|
| `01_model/` | Selected model, fixed-effect estimates, model summary, BIC selection history |
| `02_coefficients/` | Coefficient plot and coefficient table |
| `03_local_effects/` | Local marginal effect tables |
| `04_diagnostics/` | Residual diagnostics, Q–Q plot, leverage plot, diagnostic values |
| `05_local_effect_lineplots/` | Local marginal effect visualisations |

---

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
