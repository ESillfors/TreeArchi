#' Explore architectural traits for Decision 1
#'
#' Compare distributions, correlations and principal component analysis (PCA)
#' in one report. Review alternative starting sets for general-to-specific
#' modelling. The final choice depends on your biological question.
#'
#' @param setup A list returned by [setup_treearchi_data()] or
#'   [select_treearchi_data()], including one restored from setup.rds.
#' @param traits At least two distinct names from `setup$traits`. By default
#'   all setup traits are used. Supply a subset to repeat the analysis.
#' @param group_by Optional name of a column in `setup$data`, such as
#'   `"genus"`, for grouped distributions. The default pools all trees.
#'   Missing group labels form a separate group. Grouping has no effect on
#'   correlations, PCA or the observations used for either analysis.
#' @param spearman Include Spearman rank correlations. The older function name
#'   `run_treearchi_decision1()` retains its previous default of including them.
#' @param derived_from Optional named list of known calculations, for example
#'   `list(dhr = c("dbh_m", "tree_height_m"))`. Names and inputs must be
#'   columns of the setup data. If omitted, use `setup$derived_from` when
#'   present. Only pairs present in this run are marked.
#' @param show_pcs By default, show the first eight available components
#'   and any more needed to explain at least 80 percent of the variance.
#'   Supply a positive integer to override the display count. All scores
#'   and loadings are saved.
#'
#' @details
#' To compare a different subset, reuse the same setup. For example:
#' ```r
#' selected_traits <- c("dbh_m", "tree_height_m")
#' alternative <- run_treearchi_trait_selection(setup, traits = selected_traits)
#' alternative$pca$trait_correlations
#' ```
#'
#' Distributions use the finite values of each trait separately. Traits in
#' `setup$log_vars` are shown on the original and natural log scales. The
#' analysis applies each log once, leaving the setup data unchanged.
#' A grouped density curve needs at least two distinct finite values.
#' When a group has a single observation or no variation, only the median
#' is shown. Counts include groups with no finite observations.
#'
#' Both Pearson matrices, optional Spearman correlations and PCA use the same
#' rows with finite values for every selected trait. At least three such trees
#' and variation in every trait are required. No values are imputed. Compare
#' `n_complete` and the score IDs after changing subsets.
#'
#' Compatibility uses the absolute Pearson correlation after the requested
#' transformations. Free means below 0.7, Judgment means 0.7 to below 0.9,
#' and Avoid means at least 0.9. Classes use unrounded coefficients. A
#' declared mathematical dependency is a separate flag and can be important
#' even when the correlation is low. These associations can reflect tree size.
#'
#' PCA uses [stats::prcomp()] on the analysis scale with centering and unit
#' variance scaling. The largest absolute loading on each component is oriented
#' positively. Trait-PC correlations are correlations with scores. Components
#' with effectively zero variance have undefined correlations and are omitted
#' from the heatmap. The ordering uses the strongest absolute association
#' among the displayed components.
#'
#' @section Candidate trait sets:
#' Each trait is associated with its strongest absolute trait-PC correlation
#' across all non-null components, regardless of `show_pcs`. A group requires
#' the same strongest component, absolute trait-PC correlations of at least
#' 0.70 and absolute Pearson correlations of at least 0.90 on the analysis
#' scale. The signs of each pair must agree with their relative directions
#' on the component. Complete linkage groups the strongest supported pairs
#' first and requires every pair in a group to qualify. These cutoffs are
#' screening heuristics. Size or a shared calculation can also explain overlap.
#'
#' Start with all ungrouped traits and the first trait in each group
#' without declared inputs outside that group, using input order to break
#' ties or if every choice has such inputs. Each alternative swaps
#' one representative. In each draft, a calculated trait is set aside if
#' any declared input is included. Duplicate drafts and strict subsets
#' of other drafts are omitted. See `checks$set_aside` for these calculated
#' traits. These choices affect only the editable suggestions.
#' Consider the distribution, response to transformation, measurement quality
#' and biological relevance of each choice. Edit a set before reusing it as
#' `traits` and supply the same `derived_from` list. A rerun needs at least
#' two traits. No suggestion changes the input, PCA or correlations.
#'
#' Each set is checked for direct links between derived traits and any of
#' their declared inputs. In `checks$dependencies`, an empty string means
#' no declared links in that set and `NA` means no definitions supplied.
#' `linear_original` and `linear_analysis` flag numerical rank deficiency
#' on the common sample after centering and scaling (QR tolerance 1e-10).
#' These are `NA` with as many or more traits than trees. Rank checks cannot
#' rule out nonlinear or undeclared calculations. `strong_pairs` lists any
#' remaining Avoid pairs for separate review. Numerical warnings are advisory.
#'
#' Each call creates a new `01_decision1_*` folder under `setup$out_base`.
#' It contains Decision_1.pdf, decision1.rds (results and settings without
#' plots), distributions.csv, correlations.csv, pca_traits.csv and
#' pca_scores.csv. Read score IDs as text to preserve leading zeros.
#'
#' @return Invisibly, a list with `traits`, `labels`, `log_vars`, `settings`,
#'   `group_by`, `groups`, `derived_from`, `out_dir` and the following results:
#'   * `n_obs`, `n_complete`, `ids` and `included` describe all observations
#'     and the logical mask for the common analytical sample.
#'   * `distributions` contains counts and summaries by trait, scale and group.
#'   * `correlations` contains `pearson_original`, `pearson` (after transformations),
#'     optional `spearman`, `compatibility` and `derived` matrices and the
#'     `pairs` table used for the correlation CSV.
#'   * `pca` contains `trait_correlations`, `displayed`, `trait_order`,
#'     `variance` (eigenvalues, proportions and cumulative proportions),
#'     `loadings`, `scores` with observation IDs, `center` and `scale`.
#'   * `candidates` contains `groups` of possible substitutes, `retained`
#'     individual traits common to all sets, editable vectors in `sets`, one row of
#'     `checks` per set, per-trait `evidence` and the `min_pc` and `min_pair`
#'     thresholds. Evidence includes the finite count for each distribution,
#'     the strongest component and its correlation, and the weakest absolute
#'     within-group Pearson correlation on each scale. These suggestions
#'     are also saved in decision1.rds.
#'   * `plots` contains `candidates`, `distributions`, `pearson_original`, `correlations`
#'     (after transformations), `compatibility`, optional `spearman`,
#'     `trait_pc`, `scree`, `scores` and the legacy `loadings` plot. The
#'     original Pearson, Spearman, scree, score and loading plots are
#'     supplementary and remain available here outside the PDF workflow.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("dbh_m,tree_height_m,tree_vol_m3", "0.2,15,0.3",
#'              "0.4,23,1.5", "0.3,17,0.8", "0.5,21,1.9"), path)
#' setup <- setup_treearchi_data(path, tempdir(),
#'   traits = c("dbh_m", "tree_height_m", "tree_vol_m3"), preset = "amazonface")
#' d1 <- run_treearchi_trait_selection(setup)
#' d1$correlations$pairs
#' d1$pca$trait_correlations
#' d1$candidates$checks
#' selected_traits <- d1$candidates$sets[[1]]
#' @export
run_treearchi_trait_selection <- function(setup, traits = setup$traits, group_by = NULL,
                                          spearman = FALSE, derived_from = setup[["derived_from"]],
                                          show_pcs = NULL) {
  if (!is.list(setup) || !is.data.frame(setup$data) ||
      !all(c("traits", "log_vars", "labels", "ids", "out_base") %in% names(setup)) ||
      length(setup$ids) != nrow(setup$data)) {
    stop("Supply the setup object returned by setup_treearchi_data().")
  }
  if (!is.character(traits) || anyNA(traits) || length(traits) < 2) {
    stop("Choose at least two traits from setup$traits.")
  }
  if (anyDuplicated(traits)) stop("Repeated trait: ", traits[anyDuplicated(traits)])
  unknown <- setdiff(traits, setup$traits)
  if (length(unknown)) stop("Traits outside setup: ", paste(unknown, collapse = ", "))
  if (!is.logical(spearman) || length(spearman) != 1L || is.na(spearman)) {
    stop("Set spearman to TRUE or FALSE.")
  }
  if (!is.null(show_pcs) && (!is.numeric(show_pcs) || length(show_pcs) != 1L ||
      !is.finite(show_pcs) || show_pcs < 1 || show_pcs != floor(show_pcs))) {
    stop("Set show_pcs to a positive integer.")
  }
  groups <- decision1_groups(setup$data, group_by)
  traits <- unname(traits)
  derived <- decision1_dependencies(derived_from, names(setup$data), traits)
  labels <- setup$labels[traits]
  logs <- intersect(traits, setup$log_vars)
  original <- as.matrix(setup$data[traits])
  x <- original
  if (length(logs)) {
    logged <- original[, logs, drop = FALSE]
    if (any(logged <= 0 | is.infinite(logged), na.rm = TRUE)) {
      stop("Log traits must have finite, strictly positive observed values.")
    }
    x[, logs] <- log(logged)
  }

  # Both scales and PCA must describe exactly the same trees.
  keep <- rowSums(!is.finite(x)) == 0L
  complete <- x[keep, , drop = FALSE]
  if (nrow(complete) < 3L) {
    stop("Need at least three complete, finite observations across these traits. Found ",
         nrow(complete), " of ", nrow(x), ". Check missing values or try a smaller subset.")
  }
  constant <- apply(complete, 2, stats::sd) == 0
  if (any(constant)) {
    stop("Constant traits among complete observations: ",
         paste(traits[constant], collapse = ", "), ". Review the data or choose another subset.")
  }

  dist <- decision1_distributions(original, x, logs, labels, groups)
  correlations <- decision1_correlations(original[keep, , drop = FALSE], complete,
                                         spearman, derived)
  pca <- decision1_pca(complete, setup$ids[keep], show_pcs)
  settings <- list(spearman = spearman, show_pcs = length(pca$displayed), thresholds = decision1_thresholds,
                   log_base = "natural", center = TRUE, scale = TRUE)
  result <- list(traits = traits, labels = labels, log_vars = logs, settings = settings,
                 group_by = group_by, groups = groups, derived_from = derived_from,
                 n_obs = nrow(x), n_complete = nrow(complete), ids = setup$ids, included = keep,
                 distributions = dist, correlations = correlations, pca = pca,
                 out_dir = new_run_directory(setup$out_base, "01_decision1"))
  result$candidates <- decision1_candidates(result, original, x)
  result$plots <- decision1_plots(result, original, x, groups)
  write_decision1(result)
  message("Decision 1 used ", result$n_complete, " of ", result$n_obs,
          " observations for correlations and PCA. Rows with missing or non-finite values: ",
          sum(!keep), ". Results in ", result$out_dir)
  invisible(result)
}

#' @rdname run_treearchi_trait_selection
#' @export
run_treearchi_decision1 <- function(setup, traits = setup$traits, group_by = NULL,
                                    spearman = TRUE, derived_from = setup[["derived_from"]],
                                    show_pcs = NULL) {
  run_treearchi_trait_selection(setup, traits, group_by, spearman, derived_from, show_pcs)
}

decision1_groups <- function(data, group_by) {
  if (is.null(group_by)) return(rep("Overall", nrow(data)))
  if (!is.character(group_by) || length(group_by) != 1L || !group_by %in% names(data)) {
    stop("Choose one group_by column from setup$data. Received ", paste(group_by, collapse = ", "))
  }
  groups <- as.character(data[[group_by]])
  missing <- setup_missing(groups)
  if (any(missing)) {
    label <- "Missing"
    while (label %in% groups) label <- paste0("(", label, ")")
    groups[missing] <- label
  }
  groups
}

decision1_distributions <- function(original, x, logs, labels, groups) {
  # Keep the original and logged versions of a trait adjacent.
  traits <- colnames(original)
  panels <- rep(traits, times = 1L + (traits %in% logs))
  logged <- duplicated(panels)
  rows <- split(seq_along(groups), factor(groups, levels = unique(groups)))
  do.call(rbind, lapply(seq_along(panels), function(i) {
    trait <- panels[i]
    values <- if (logged[i]) x[, trait] else original[, trait]
    do.call(rbind, lapply(names(rows), function(group) {
      raw <- values[rows[[group]]]
      v <- raw[is.finite(raw)]
      q <- stats::quantile(v, names = FALSE)
      data.frame(trait = trait, label = unname(labels[trait]),
                 scale = if (logged[i]) "log" else "original", group = group,
                 n = length(v), missing = sum(is.na(raw)), non_finite = sum(is.infinite(raw)),
                 mean = if (length(v)) mean(v) else NA_real_, sd = stats::sd(v),
                 min = q[1], q1 = q[2], median = q[3], q3 = q[4], max = q[5])
    }))
  }))
}

decision1_dependencies <- function(derived_from, columns, traits) {
  # Direct links run from a derived trait (row) to its inputs (columns).
  links <- matrix(FALSE, length(traits), length(traits), dimnames = list(traits, traits))
  if (is.null(derived_from)) return(links)
  derived <- names(derived_from)
  if (!is.list(derived_from) || is.null(derived) || anyNA(derived) ||
      any(!nzchar(derived)) || anyDuplicated(derived)) {
    stop("Supply derived_from as a named list of derived traits and their input columns.")
  }
  for (d in derived) {
    parts <- derived_from[[d]]
    if (!is.character(parts) || !length(parts) || anyNA(parts) || d %in% parts) {
      stop("Supply input column names other than ", d, " for derived_from[['", d, "']].")
    }
    unknown <- setdiff(c(d, parts), columns)
    if (length(unknown)) stop("Unknown derived_from columns: ", paste(unknown, collapse = ", "))
    if (d %in% traits) links[d, intersect(parts, traits)] <- TRUE
  }
  links
}

decision1_thresholds <- c(Judgment = 0.7, Avoid = 0.9)

decision1_compatibility <- function(r) {
  ifelse(abs(r) >= decision1_thresholds[["Avoid"]], "Avoid",
         ifelse(abs(r) >= decision1_thresholds[["Judgment"]], "Judgment", "Free"))
}

decision1_correlations <- function(original, x, spearman, links) {
  pearson_original <- stats::cor(original)
  pearson <- stats::cor(x)
  ranks <- if (spearman) stats::cor(original, method = "spearman")
  compatibility <- decision1_compatibility(pearson)
  diag(compatibility) <- NA_character_
  derived <- links | t(links)

  # One row per pair. Keep the direction of a declared dependency separately
  # from the symmetric statistical classification.
  ij <- which(upper.tri(pearson), arr.ind = TRUE)
  pairs <- data.frame(trait_1 = colnames(x)[ij[, 1]], trait_2 = colnames(x)[ij[, 2]],
                      pearson_original = pearson_original[ij], pearson_transformed = pearson[ij])
  if (spearman) pairs$spearman <- ranks[ij]
  pairs$compatibility <- compatibility[ij]
  pairs$derived <- derived[ij]
  pairs$dependency <- ifelse(links[ij], paste(pairs$trait_1, "uses", pairs$trait_2),
                             ifelse(t(links)[ij], paste(pairs$trait_2, "uses", pairs$trait_1), ""))
  pairs$n <- nrow(x)
  list(pearson_original = pearson_original, pearson = pearson, spearman = ranks,
       compatibility = compatibility, derived = derived, pairs = pairs)
}

decision1_pca <- function(x, ids, show_pcs = NULL) {
  fit <- stats::prcomp(x, center = TRUE, scale. = TRUE)
  # Orient each axis consistently for the scores, loadings and correlations.
  flip <- apply(fit$rotation, 2, function(v) sign(v[which.max(abs(v))]))
  fit$rotation <- sweep(fit$rotation, 2, flip, "*")
  fit$x <- sweep(fit$x, 2, flip, "*")
  eigenvalues <- fit$sdev^2
  proportion <- eigenvalues / sum(eigenvalues)
  pcs <- colnames(fit$rotation)
  variance <- data.frame(component = pcs, eigenvalue = eigenvalues,
                         proportion = proportion, cumulative = cumsum(proportion))

  # For standardized PCA, cor(trait, score) is rotation times the score SD.
  r_pc <- sweep(fit$rotation, 2, fit$sdev, "*")
  r_pc <- pmax(pmin(r_pc, 1), -1) # Roundoff at perfect correlation.
  active <- proportion > .Machine$double.eps
  r_pc[, !active] <- NA_real_
  if (is.null(show_pcs)) {
    show_pcs <- max(8L, which(variance$cumulative >= 0.8 - 1e-14)[1L])
  }
  displayed <- pcs[seq_len(min(show_pcs, sum(active)))]
  strength <- abs(r_pc[, displayed, drop = FALSE])
  strongest <- max.col(strength, ties.method = "first")
  peak <- strength[cbind(seq_len(nrow(strength)), strongest)]
  trait_order <- rownames(r_pc)[order(strongest, -peak)]

  list(variance = variance, loadings = fit$rotation, trait_correlations = r_pc,
       displayed = displayed, trait_order = trait_order,
       scores = data.frame(id = ids, fit$x, row.names = NULL),
       center = fit$center, scale = fit$scale)
}

write_decision1 <- function(result) {
  pca <- result$pca
  traits <- result$traits
  # One row for every trait-component combination, including undisplayed PCs.
  pcs <- pca$variance
  pca_traits <- data.frame(
    trait = rep(traits, nrow(pcs)), label = rep(unname(result$labels), nrow(pcs)),
    scale = rep(ifelse(traits %in% result$log_vars, "log", "original"), nrow(pcs)),
    component = rep(pcs$component, each = length(traits)),
    correlation = as.vector(pca$trait_correlations), loading = as.vector(pca$loadings),
    variance_percent = rep(100 * pcs$proportion, each = length(traits)),
    cumulative_percent = rep(100 * pcs$cumulative, each = length(traits)),
    n = result$n_complete
  )
  tables <- list(distributions = result$distributions, correlations = result$correlations$pairs,
                 pca_traits = pca_traits, pca_scores = pca$scores)
  for (name in names(tables)) {
    utils::write.csv(tables[[name]], file.path(result$out_dir, paste0(name, ".csv")),
                     row.names = FALSE, fileEncoding = "UTF-8")
  }
  saveRDS(result[names(result) != "plots"], file.path(result$out_dir, "decision1.rds"))
  write_decision1_report(result)
}
