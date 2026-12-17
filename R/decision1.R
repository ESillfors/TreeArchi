#' Explore tree traits for Decision 1
#'
#' Compare distributions, Pearson and Spearman correlations, and principal
#' component analysis (PCA) in one run. Choose traits using the results and
#' the biological question. The function never selects or removes traits.
#'
#' @param setup A list returned by [setup_treearchi_data()] or
#'   [select_treearchi_data()], including one restored from setup.rds.
#' @param traits At least two distinct names from `setup$traits`, in display
#'   order. Omit to explore all traits from setup.
#'
#' @details
#' Distributions use the finite observations of each trait separately, on
#' the original scale and additionally on the natural log scale for traits
#' in `setup$log_vars`. The two correlation matrices and PCA use the same
#' rows, finite across all selected traits, with these logs applied once.
#' Changing the subset can change the sample. At least three such rows and
#' variation in each selected trait are required. No values are imputed.
#'
#' PCA uses [stats::prcomp()] with centering and unit variance scaling.
#' Loadings are the rotation coefficients. Component signs are arbitrary.
#' These exploratory relationships include tree size effects.
#'
#' Each call writes CSV tables, PNG figures and a numerical snapshot
#' (`decision1.rds`, without plots) to a new `01_decision1_*` folder in
#' `setup$out_base`. No source CSV is reread and setup is left unchanged.
#'
#' @return Invisibly, a list with `traits`, `labels`, `log_vars`, `n_obs`,
#'   `n_complete`, `out_dir` and the following results:
#'   * `distributions`: counts and descriptive statistics by trait and scale.
#'   * `correlations`: square matrices `pearson` and `spearman`.
#'   * `pca`: `variance` (eigenvalues, proportions and cumulative proportions),
#'     `loadings`, `scores` with observation IDs, `center` and `scale`.
#'   * `plots`: ggplot objects named `distributions`, `correlations`,
#'     `loadings` and `scores`.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("dbh_m,tree_height_m,tree_vol_m3", "0.2,15,0.3",
#'              "0.4,23,1.5", "0.3,17,0.8", "0.5,21,1.9"), path)
#' setup <- setup_treearchi_data(path, tempdir(),
#'   traits = c("dbh_m", "tree_height_m", "tree_vol_m3"), preset = "amazonface")
#' results <- run_treearchi_decision1(setup)
#' results$correlations$pearson
#' smaller <- run_treearchi_decision1(setup, traits = c("dbh_m", "tree_height_m"))
#' smaller$pca$variance
#' @export
run_treearchi_decision1 <- function(setup, traits = setup$traits) {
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

  traits <- unname(traits)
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

  # All multivariate results must describe the same trees within a run.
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

  dist <- decision1_distributions(original, x, logs, labels)
  correlations <- list(pearson = stats::cor(complete),
                       spearman = stats::cor(complete, method = "spearman"))
  fit <- stats::prcomp(complete, center = TRUE, scale. = TRUE)
  eigenvalues <- fit$sdev^2
  proportion <- eigenvalues / sum(eigenvalues)
  variance <- data.frame(component = colnames(fit$rotation), eigenvalue = eigenvalues,
                         proportion = proportion, cumulative = cumsum(proportion))
  pca <- list(variance = variance, loadings = fit$rotation,
              scores = data.frame(id = setup$ids[keep], fit$x, row.names = NULL),
              center = fit$center, scale = fit$scale)

  result <- list(traits = traits, labels = labels, log_vars = logs,
                 n_obs = nrow(x), n_complete = nrow(complete),
                 distributions = dist$summary, correlations = correlations, pca = pca,
                 out_dir = new_run_directory(setup$out_base, "01_decision1"))
  result$plots <- decision1_plots(result, dist$values)
  write_decision1(result)
  message("Decision 1: ", result$n_complete, " of ", result$n_obs,
          " observations used for correlations and PCA. Results in ", result$out_dir)
  invisible(result)
}

decision1_distributions <- function(original, x, logs, labels) {
  # Keep the original and logged versions of a trait adjacent.
  traits <- colnames(original)
  panels <- rep(traits, times = 1L + (traits %in% logs))
  logged <- duplicated(panels)
  values <- lapply(seq_along(panels), function(i) {
    v <- if (logged[i]) x[, panels[i]] else original[, panels[i]]
    v[is.finite(v)]
  })
  summary <- do.call(rbind, lapply(seq_along(panels), function(i) {
    v <- values[[i]]
    raw <- original[, panels[i]]
    q <- stats::quantile(v, names = FALSE)
    data.frame(trait = panels[i], label = unname(labels[panels[i]]),
               scale = if (logged[i]) "log" else "original", n = length(v),
               missing = sum(is.na(raw)), non_finite = sum(is.infinite(raw)),
               mean = mean(v), sd = stats::sd(v), min = q[1], q1 = q[2],
               median = q[3], q3 = q[4], max = q[5])
  }))
  list(summary = summary, values = values)
}

write_decision1 <- function(result) {
  folder <- result$out_dir
  tables <- c(list(distributions = result$distributions), result$correlations,
              list(pca_variance = result$pca$variance, pca_loadings = result$pca$loadings,
                   pca_scores = result$pca$scores))
  for (name in names(tables)) {
    tab <- tables[[name]]
    utils::write.csv(tab, file.path(folder, paste0(name, ".csv")),
                     row.names = is.matrix(tab), fileEncoding = "UTF-8")
  }
  saveRDS(result[names(result) != "plots"], file.path(folder, "decision1.rds"))

  panels <- nrow(result$distributions)
  columns <- decision1_panel_columns(panels)
  side <- max(7, 3.5 + 0.47 * length(result$traits))
  for (name in names(result$plots)) {
    size <- switch(name,
      distributions = c(4.5 * columns, 0.7 + 2.1 * ceiling(panels / columns)),
      scores = c(7, 5),
      c(side + 1, side)
    )
    ggplot2::ggsave(file.path(folder, paste0(name, ".png")), result$plots[[name]],
                    width = min(48, size[1]), height = min(48, size[2]), dpi = 150, bg = "white")
  }
}
