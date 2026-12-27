#' Measure selection stability by repeated subsampling
#'
#' Draw trees without replacement, optionally within strata. For each draw,
#' repeat the main model's transformations and selection and compare BIC with
#' two models refitted on the very same rows. The guard counts the intercept,
#' every full-model term, the residual variance and any random-intercept variance.
#' @param data Raw data frame, or path to a CSV.
#' @param response,forced Response and forced size columns.
#' @param predictors Candidate predictor names.
#' @param drop_shares Fractions to omit in each stratum, from zero to less than one.
#' @param reps Positive number of draws per fraction.
#' @param seed Random seed for the draws.
#' @param by_group Optional column used to stratify sampling.
#' @inheritParams run_treearchi_mlr
#' @param out_dir Optional directory for two tables and one PNG.
#' @return A list with term frequencies, replicate BICs, a frequency plot,
#'   original row indices for each draw and the full-data selected terms.
#' @seealso [run_treearchi_bootstrap()] for stability of the estimates
#'   conditional on the selected terms.
#' @examples
#' \donttest{
#' set.seed(81)
#' d <- data.frame(x = rnorm(80), z = rnorm(80), genus = rep(1:8, 10))
#' d$y <- d$x + d$genus / 10 + rnorm(80)
#' stability <- run_treearchi_subsampling(d, "y", "x", "z", .1, reps = 2)
#' stability$frequencies
#' }
#' @export
run_treearchi_subsampling <- function(data, response, forced, predictors,
                                      drop_shares = c(.10, .20, .30, .40), reps = 20, seed = 1,
                                      by_group = NULL, random_effect_var = "genus",
                                      out_dir = NULL, log_vars = NULL) {
  if (is.character(data) && length(data) == 1L) data <- read_messy_csv(data)
  vars <- union(predictors, forced)
  required <- unique(c(response, vars, random_effect_var, by_group))
  if (!is.data.frame(data) || !all(required %in% names(data)) || length(by_group) > 1L) {
    stop("Supply data with the response, predictors and any requested grouping columns.")
  }
  if (!length(drop_shares) || !is.numeric(drop_shares) || anyNA(drop_shares) ||
      any(drop_shares < 0 | drop_shares >= 1) || anyDuplicated(drop_shares) ||
      length(reps) != 1L || !is.finite(reps) || reps < 1 || reps != floor(reps)) {
    stop("Use distinct drop shares in [0, 1) and a positive integer reps.")
  }
  rows <- which(stats::complete.cases(data[required]))
  groups <- if (is.null(by_group)) list(rows) else split(rows, data[[by_group]][rows], drop = TRUE)
  sizes <- lengths(groups)
  terms <- build_int_quad_terms(vars)
  minimum <- length(terms) + 2L + as.integer(!is.null(random_effect_var)) + 20L
  counts <- vapply(drop_shares, function(share) sum(round(sizes * (1 - share))), numeric(1))
  if (any(counts < minimum)) {
    stop("Too few trees after subsampling. Need at least ", minimum,
         " (full model parameter count + 20), found ", min(counts), ".")
  }

  log_vars <- model_log_vars(unique(c(response, vars)), log_vars)
  random <- random_intercept(random_effect_var)
  prepare <- function(i) {
    sub <- prepare_model_data(data[i, , drop = FALSE], response, vars, log_vars = log_vars)
    if (!is.null(random_effect_var)) sub[[random_effect_var]] <- data[[random_effect_var]][i]
    sub
  }
  select <- function(d) {
    run_interaction_quadratic_bic(d, response, forced, predictors, random)$selected
  }
  reference <- select(prepare(rows))$terms
  refit_bic <- function(terms, d) {
    stats::BIC(fit_model(make_formula(response, terms, random), d, na_action = stats::na.fail))
  }
  draws <- expand.grid(replicate = seq_len(reps), drop_share = drop_shares)
  draws$n <- rep(counts, each = reps)
  indices <- vector("list", nrow(draws))
  present <- matrix(FALSE, nrow(draws), length(terms))
  set.seed(seed)
  for (i in seq_len(nrow(draws))) {
    share <- draws$drop_share[i]
    indices[[i]] <- sort(unlist(lapply(groups, function(g) {
      g[sample.int(length(g), round(length(g) * (1 - share)), replace = FALSE)]
    }), use.names = FALSE))
    d <- prepare(indices[[i]])
    fit <- select(d)
    present[i, ] <- term_keys(terms) %in% term_keys(fit$terms)
    draws$selected_bic[i] <- fit$BIC
    draws$full_data_terms_bic[i] <- refit_bic(reference, d)
    draws$main_effects_bic[i] <- refit_bic(vars, d)
  }
  frequencies <- dplyr::bind_rows(lapply(drop_shares, function(share) {
    data.frame(drop_share = share, term = terms,
               frequency = colMeans(present[draws$drop_share == share, , drop = FALSE]))
  }))
  p <- ggplot2::ggplot(frequencies, ggplot2::aes(factor(.data$drop_share), .data$term,
                                                fill = .data$frequency)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f%%", 100 * .data$frequency))) +
    ggplot2::scale_fill_gradient(low = "#F5EFFA", high = "#D477A6", limits = c(0, 1), guide = "none") +
    ggplot2::labs(x = "Fraction omitted", y = NULL, title = "Selection frequency") +
    treearchi_heatmap_theme()
  if (!is.null(out_dir)) {
    safe_write_csv(frequencies, file.path(out_dir, "SELECTION_FREQUENCY.csv"))
    safe_write_csv(draws, file.path(out_dir, "SUBSAMPLE_BIC.csv"))
    safe_ggsave(file.path(out_dir, "SELECTION_FREQUENCY.png"), p, 10, max(5, 1.5 + .32 * length(terms)))
  }
  list(frequencies = frequencies, replicates = draws, plot = p,
       indices = indices, full_data_terms = reference)
}
