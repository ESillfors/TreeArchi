#' Explore architectural traits for Decision 1
#'
#' Compare distributions, correlations and principal component analysis (PCA)
#' in one report. Review the starting set for general-to-specific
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
#' @param show_pcs Optional number of active components to display.
#' @param response Response column, excluded from the starting predictors.
#' @param density_traits Traits to include on the distribution page.
#' @param pca_traits Traits for PCA. Correlations still use all selected traits.
#' @param pca_cumulative Cumulative variance target in (0, 1].
#' @details The PDF presents densities, Pearson correlations, sorted PCA bars
#'   and correlation circles, followed by the proposed starting set. Correlation
#'   strength alone never excludes a trait. Original and analysis scales are
#'   checked for exact linear dependence in input order, with declared
#'   calculations considered last. The AmazonFACE preset adds three ratio
#'   declarations and prevents the height, crown start and depth triple.
#' @return A list with original and transformed measurements, settings,
#'   identifiers, distributions, correlations, PCA results, plots and an
#'   output directory. The starting table is in `candidates$table` and
#'   editable predictors are in `candidates$retained`.
#' @examples
#' \donttest{
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("dbh_m,tree_height_m,tree_vol_m3", "0.2,15,0.3",
#'              "0.4,23,1.5", "0.3,17,0.8", "0.5,21,1.9"), path)
#' setup <- setup_treearchi_data(path, tempdir(),
#'   traits = c("dbh_m", "tree_height_m", "tree_vol_m3"), preset = "amazonface")
#' d1 <- run_treearchi_trait_selection(setup)
#' d1$correlations$pairs
#' d1$pca$trait_correlations
#' d1$candidates$table
#' selected_traits <- d1$candidates$sets[[1]]
#' }
#' @export
run_treearchi_trait_selection <- function(setup, traits = setup$traits, group_by = NULL,
                                          spearman = FALSE, derived_from = setup[["derived_from"]],
                                          show_pcs = NULL, response = NULL, density_traits = response,
                                          pca_traits = traits, pca_cumulative = 0.80) {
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
  if (is.null(response)) {
    response <- if ("projected_area_m2" %in% traits) "projected_area_m2" else traits[1]
  }
  if (length(response) != 1L || !response %in% traits) stop("Choose one response from traits.")
  if (is.null(density_traits)) density_traits <- response
  validate_plot_traits(density_traits, traits)
  validate_plot_traits(pca_traits, traits, 2L)
  if (length(pca_cumulative) != 1L || !is.numeric(pca_cumulative) ||
      !is.finite(pca_cumulative) || pca_cumulative <= 0 || pca_cumulative > 1) {
    stop("pca_cumulative must be in (0, 1].")
  }
  height_identity <- NULL
  if (identical(setup$preset, "amazonface")) {
    height_identity <- c("tree_height_m", "csh_raw", "ch_raw")
    defaults <- amazonface_dependencies(traits)
    for (v in names(defaults)) derived_from[[v]] <- union(derived_from[[v]], defaults[[v]])
  }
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
  pca <- decision1_pca(complete[, pca_traits, drop = FALSE], setup$ids[keep], show_pcs, pca_cumulative)
  settings <- list(spearman = spearman, show_pcs = length(pca$displayed), thresholds = decision1_thresholds,
                   log_base = "natural", center = TRUE, scale = TRUE)
  result <- list(response = response, density_traits = density_traits, pca_traits = pca_traits,
                 pca_cumulative = pca_cumulative, height_identity = height_identity,
                 original = original, analysis = x, traits = traits,
                 group_data = setup$data[setdiff(names(setup$data), traits)], labels = labels, log_vars = logs, settings = settings,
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
                                    show_pcs = NULL, response = NULL, density_traits = response,
                                          pca_traits = traits, pca_cumulative = 0.80) {
  run_treearchi_trait_selection(setup, traits, group_by, spearman, derived_from, show_pcs,
                                 response, density_traits, pca_traits, pca_cumulative)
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

decision1_pca <- function(x, ids, show_pcs = NULL, cumulative = 0.80) {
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
    show_pcs <- which(variance$cumulative >= cumulative - 1e-14)[1L]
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
  traits <- result$pca_traits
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
