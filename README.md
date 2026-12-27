<p align="center" class="brand">
  <img src="man/figures/logo.png" width="360" alt="TreeArchi logo">
</p>

# TreeArchi

TreeArchi is an R package for studying how tree architectural traits vary
at a given tree size. It fits linear models with an optional random
intercept and estimates how the relationships change across trait values.

<p align="center">
  <img src="man/figures/TreeArchi_workflow.png" width="100%" alt="TreeArchi workflow from a tree trait CSV through trait selection and size control, model evaluation and interpretation, with optional group and sensitivity analyses">
</p>

## Three stages, three decisions

**Start.** Prepare one CSV file: one row per tree, one column per trait. Include
a tree identifier (`tls_id`) and, if used, a grouping column such as `genus`.

```r
library(TreeArchi)

data_path <- "my_trees.csv"
out_base  <- "results"

response <- "projected_area_m2"
traits <- c(response, "tree_vol_m3", "dbh_m", "tree_height_m",
            "alpha_volume_m3", "csh_raw", "branch_len", "sba_degrees")
metric_traits <- setdiff(traits, "sba_degrees")   # angles and ratios are not logged

setup <- setup_treearchi_data(data_path, out_base, traits = traits,
                              log_vars = metric_traits)
```

### Stage 1: Trait selection and size control

**Decision 1: Which traits to include?** Start with one response and a broad set
of biologically relevant predictors. Open `Decision_1.pdf`.

- Density plot: log-transform the response if it is skewed.
- Correlation matrix: if two predictors are almost linearly related, keep only
  one, unless there is a biological reason for both.
- Trait formulas: if one trait is calculated from two others, leave one of the
  three out.

```r
run_treearchi_trait_selection(setup, response = response)
predictors <- c("tree_height_m", "csh_raw", "sba_degrees")
```

**Decision 2: Which size control?** Overall tree size is always kept: tree volume,
DBH or AGB. To study fine-scale variation among crowns of equal size, add alpha
volume or total branch length to `predictors`.

```r
size <- "tree_vol_m3"
run_treearchi_decision2(setup, size)
```

### Stage 2: Model selection and evaluation

Quadratic terms and pairwise interactions are added automatically, and BIC drops
the unsupported terms.

```r
fit <- run_treearchi_mlr(data_path, out_base,
                         response_var = response,
                         forced_var = size,
                         predictor_vars = predictors,
                         random_effect_var = "genus")
```

**Decision 3: Is the model adequate?**

- Residual plot: no pattern.
- Q-Q plot: points follow the line.
- Leverage plot: check the effect of dominant trees.
- Subsampling: the same terms are kept.
- Bootstrap: the estimates stay similar.

```r
fit$diagnostics$p_combined
run_treearchi_subsampling(setup$data, response, size, predictors)
run_treearchi_bootstrap(fit)
```

If the model is not adequate, change `predictors` and run it again.

### Stage 3: Interpretation

Effects of logged traits are read as % changes, and effects of angles and ratios
per original unit. The estimates describe associations, not causes.

```r
fit$local_effects
fit$local_effect_lineplots
```

### Optional

Use these only if the research question requires them: `run_treearchi_sensitivity()`,
`run_treearchi_group_mlr()` and `piecewiseSEM::psem()`.

## Installation

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("ESillfors/TreeArchi", ref = "TreeArchi-v0.2.0", build_vignettes = TRUE)
```

---

## Data input format

TreeArchi expects a tabular dataset in **CSV** format.

- Both **comma-separated (`.csv`)** and **semicolon-separated (`;`)** CSV files are supported. The separator is detected automatically.
- The first row must contain column names.
- The column names must match the argument values exactly.

### Model columns

| Argument | Description | Expected type |
|----------|-------------|---------------|
| `response_var` | Response variable | Numeric |
| `forced_var` | Predictor that is always retained in the model | Numeric |
| `predictor_vars` | Candidate predictor variables | Numeric |
| `random_effect_var` | Optional random intercept column, defaulting to `genus` | Character or factor |
| `id_col` | Unique observation identifier | Character or integer |

The fit uses complete rows for the selected columns. Set `random_effect_var = NULL`
to fit by ordinary least squares. The four modelling functions read their own
`log_vars` setting. The default `NULL` uses TreeArchi's metric list.
Pass column names to override it, or `character(0)` to disable logging.
To reuse setup choices, pass `intersect(setup$log_vars, c(response, size, predictors))`
as `log_vars`. Each fit reports both lists.

---

### Setup options

Use a point or comma as the decimal separator. Quote decimal commas in
comma-separated files. Thousands separators are unsupported. For interactive
selection, preset labels or alternative trait sets, see the installed guide.

```r
vignette("treearchi-workflow", package = "TreeArchi")
```

## Group comparison

Use the selected terms from the main fit. Group comparisons refit those terms without a new search. The
example allows the forced size slope to vary across plots.

```r
selected <- fit$model_result$selected$terms
comparison <- run_treearchi_group_mlr(
  data_path, out_base,
  response_var = "projected_area_m2", group_var = "plot",
  predictor_vars = c(size, predictors), selected_terms = selected, group_slopes = size,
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
Ordinary linear models use partial F-tests.

Group-specific squares and interactions belong in `group_extra_terms`.
Each must already occur in the selected model.

---

## Height–DBH shift groups

TreeArchi can classify trees according to whether they are shorter or taller than expected for their DBH.

```r
dat <- read.csv(data_path)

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
sensitivity <- run_treearchi_sensitivity(
  data_path, out_base, response_var = response, group_var = "plot",
  predictor_vars = c(size, predictors), selected_terms = selected,
  group_slopes = size, target_groups = "P1", trim_vars = "tree_height_m",
  trim_props = c(0, 0.1, 0.2), trim_tails = "upper",
  run_diagnostics = FALSE, redraw_lineplots = FALSE
)
sensitivity$status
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
`RUN_SUMMARY.csv` records N, BIC and terms. The main fit also has subsampling frequencies and bootstrap intervals.
The two sets of local effects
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
the selection method and each variable's transformation. `model_summary.txt`
and `fixed_effects.csv` describe the fit. `local_effects.csv` and
`local_effects.png` show local slopes with 95% intervals and cell counts.
`diagnostics.png` contains four panels. Set `fig_format = "pdf"` for PDF
figures or `audit = TRUE` to add detailed fit records under `audit/`.

## Main functions

| Purpose | Functions |
|---|---|
| Data setup | `setup_treearchi_data()`, `select_treearchi_data()` |
| Trait selection and size control | `run_treearchi_trait_selection()`, `run_treearchi_decision2()` |
| Model fitting | `run_treearchi_mlr()` |
| Selection and estimate stability | `run_treearchi_subsampling()`, `run_treearchi_bootstrap()` |
| Group comparisons | `run_treearchi_group_mlr()`, `make_treearchi_shift_groups()` |
| Sensitivity | `run_treearchi_sensitivity()`, `collect_treearchi_sensitivity_effects()` |
| Sensitivity summaries | `select_treearchi_sensitivity_top_cases()`, `select_treearchi_convergence_cases()` |
| Sensitivity plots | `plot_treearchi_sensitivity_gradient()`, `redraw_treearchi_sensitivity_lineplots()` |
| Distribution and PCA plots | `plot_treearchi_distributions()`, `plot_treearchi_pca()`, `plot_treearchi_pca3d()` |
| Model surfaces | `plot_treearchi_surface3d()`, `plot_treearchi_surfaces3d()` |

`run_treearchi_decision1()` remains available for earlier scripts.

## Status

TreeArchi is under active development and is currently intended for research workflows involving TLS-derived tree architectural traits, structural ecology, and size-controlled trait relationship modelling.

---

## Citation

If you use TreeArchi in scientific work, please cite the accompanying manuscript once available.
