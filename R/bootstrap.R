#' Measure the stability of the estimates by bootstrap
#'
#' Draw trees with replacement and refit the selected model to each sample. The
#' terms stay the same, so the intervals describe the estimates of the selected
#' model. They do not include uncertainty from model selection, which
#' [run_treearchi_subsampling()] describes.
#' @param fit Result of [run_treearchi_mlr()].
#' @param reps Number of bootstrap samples.
#' @param level Confidence levels of the percentile intervals. All levels use the
#'   same bootstrap samples.
#' @param seed Random seed.
#' @param out_dir Optional directory for the table BOOTSTRAP_ESTIMATES.csv.
#' @return A data frame with one row per non-intercept term, its estimate,
#'   percentile intervals (lower_95, upper_95, lower_99 and upper_99 by default),
#'   the share of complete fits with the same sign (same_sign) and their count (fits).
#' @examples
#' set.seed(81)
#' trees <- data.frame(tls_id = 1:80, size = rnorm(80), width = rnorm(80))
#' trees$area <- trees$size + trees$width + rnorm(80)
#' path <- tempfile(fileext = ".csv")
#' write.csv(trees, path, row.names = FALSE)
#' fit <- run_treearchi_mlr(path, tempfile(), "area", "size", "width",
#'                          random_effect_var = NULL)
#' run_treearchi_bootstrap(fit, reps = 50, out_dir = tempfile())
#' @export
run_treearchi_bootstrap <- function(fit, reps = 2000, level = c(.95, .99), seed = 1,
                                    out_dir = NULL) {
  model <- fit$selected_model
  coefs <- function(m) if (inherits(m, "merMod")) lme4::fixef(m) else stats::coef(m)
  estimate <- coefs(model)
  estimate <- estimate[names(estimate) != "(Intercept)"]
  d <- as.data.frame(fit$data_used)
  d <- d[stats::complete.cases(d[all.vars(stats::formula(model))]), , drop = FALSE]
  refit <- function(i) {
    b <- tryCatch(suppressMessages(suppressWarnings(
      coefs(if (inherits(model, "merMod")) fit_lmer(stats::formula(model), d[i, , drop = FALSE])
            else stats::lm(stats::formula(model), d[i, , drop = FALSE])))),
      error = function(e) NULL)
    if (is.null(b)) rep(NA_real_, length(estimate)) else unname(b[names(estimate)])
  }
  set.seed(seed)
  draws <- do.call(rbind, lapply(seq_len(reps), function(r) {
    refit(sample.int(nrow(d), replace = TRUE))
  }))
  colnames(draws) <- names(estimate)
  ok <- stats::complete.cases(draws)
  draws <- draws[ok, , drop = FALSE]
  intervals <- lapply(level, function(l) {
    q <- t(apply(draws, 2, stats::quantile, c((1 - l) / 2, (1 + l) / 2)))
    colnames(q) <- paste0(c("lower_", "upper_"), 100 * l)
    q
  })
  out <- data.frame(
    term = names(estimate), estimate = unname(estimate), do.call(cbind, intervals),
    same_sign = colMeans(sign(draws) == rep(sign(estimate), each = nrow(draws))),
    fits = sum(ok), row.names = NULL)
  if (!is.null(out_dir)) safe_write_csv(out, file.path(out_dir, "BOOTSTRAP_ESTIMATES.csv"))
  out
}
