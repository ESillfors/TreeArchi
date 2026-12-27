#' Weights that turn fixed effects into a local marginal effect
#'
#' The local effect of `focal` is the derivative of the linear predictor with
#' respect to `focal`. It is a linear combination `sum(w * fixed_coefficients(model))`.
#' Every fixed-effect term that contains `focal` (main effect, `I(focal^2)`,
#' two- or three-way interactions, group-specific terms such as
#' `plot_factor4:focal`) contributes its derivative, multiplied by the values
#' of the other parts of the term taken from `at`.
#'
#' Values in `at` are on the analysis scale (log-transformed and centred, as
#' in the fitted data). Parts missing from `at` are set to 0: for centred
#' predictors this is their mean, and for group dummies (for example
#' `plot_factor4`) it means the reference group. To evaluate group `4`, give
#' `at = list(..., plot_factor4 = 1)`.
#'
#' @param model A fitted linear or mixed model.
#' @param focal Name of the focal predictor.
#' @param at Named list or vector of values.
#' @return A named numeric vector of weights, one per fixed effect.
#' @keywords internal
#' @noRd
local_effect_weights <- function(model, focal, at = list()) {
  b <- fixed_coefficients(model)
  at <- as.list(at)
  quad <- paste0("I(", focal, "^2)")
  part_value <- function(p) if (is.null(at[[p]])) 0 else as.numeric(at[[p]])
  w <- stats::setNames(numeric(length(b)), names(b))
  for (nm in names(b)) {
    if (nm == "(Intercept)") next
    parts <- strsplit(nm, ":", fixed = TRUE)[[1]]
    is_lin <- parts == focal
    is_sq <- parts == quad
    k <- sum(is_lin) + sum(is_sq)
    if (k == 0L) next
    if (k > 1L) stop("Term '", nm, "' contains '", focal, "' more than once; not supported.")
    if (any(is_sq) && is.null(at[[focal]])) {
      stop("Give a value for '", focal, "' in `at`: the model has ", nm, ".")
    }
    deriv <- if (any(is_lin)) 1 else 2 * as.numeric(at[[focal]])
    others <- parts[!(is_lin | is_sq)]
    other_value <- if (length(others)) prod(vapply(others, part_value, numeric(1))) else 1
    w[nm] <- deriv * other_value
  }
  w
}

#' Local marginal effect with a delta-method confidence interval
#'
#' Standard error is `sqrt(w' V w)` with `V = vcov(model)`. When both the
#' response and `focal` are log-transformed without a shift, the estimate is
#' an elasticity. The interval is conditional on the selected model; it does
#' not include model-selection uncertainty.
#'
#' @inheritParams local_effect_weights
#' @param level Confidence level.
#' @return A one-row tibble: `focal`, `estimate`, `se`, `lower`, `upper`,
#'   `level`.
#' @keywords internal
#' @noRd
local_effect_ci <- function(model, focal, at = list(), level = 0.95) {
  w <- local_effect_weights(model, focal, at)
  lincomb_ci(model, w, focal, level)
}

#' Difference between two local effects (for example two groups)
#'
#' Estimates `effect(at_a) - effect(at_b)` with a delta-method interval.
#'
#' @inheritParams local_effect_ci
#' @param at_a,at_b Named lists of values for the two situations compared.
#' @keywords internal
#' @noRd
local_effect_diff <- function(model, focal, at_a, at_b, level = 0.95) {
  w <- local_effect_weights(model, focal, at_a) - local_effect_weights(model, focal, at_b)
  lincomb_ci(model, w, focal, level)
}

#' @keywords internal
#' @noRd
lincomb_ci <- function(model, w, focal, level) {
  b <- fixed_coefficients(model)
  V <- as.matrix(stats::vcov(model))
  est <- sum(w * b)
  se <- sqrt(drop(t(w) %*% V %*% w))
  z <- stats::qnorm(1 - (1 - level) / 2)
  tibble::tibble(focal = focal, estimate = est, se = se,
                 lower = est - z * se, upper = est + z * se, level = level)
}
