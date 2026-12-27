#' Fit an LMM by maximum likelihood with TreeArchi's fixed settings
#'
#' @param formula_obj Model formula.
#' @param dat Data frame.
#' @param inference If `TRUE` and lmerTest is installed, fit with
#'   `lmerTest::lmer()` so that p-values are available; otherwise `lme4::lmer()`.
#' @param na_action Missing-value handling. Model selection uses
#'   `stats::na.fail` so that every candidate model uses the same rows.
#' @keywords internal
#' @noRd
fit_lmer <- function(formula_obj, dat, inference = FALSE, na_action = stats::na.omit) {
  use_lmertest <- inference && requireNamespace("lmerTest", quietly = TRUE)
  fitter <- if (use_lmertest) lmerTest::lmer else lme4::lmer
  tryCatch(fitter(
    formula_obj,
    data = dat,
    REML = FALSE,
    na.action = na_action,
    control = lme4::lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 2e5),
      check.scaleX = "warning"
    )
  ), error = function(e) {
    # Older lmerTest binaries built against lme4 1.x can lack this import
    # on lme4 2.x. Only this namespace failure permits a fallback.
    if (!use_lmertest || !grepl("forceNewMerMod", conditionMessage(e), fixed = TRUE)) stop(e)
    warning("Incompatible lmerTest build. Reinstall lmerTest against the current lme4. ",
            "Using lme4 without Satterthwaite inference for this fit.")
    fit_lmer(formula_obj, dat, inference = FALSE, na_action = na_action)
  })
}

random_intercept <- function(variable) {
  if (!is.null(variable)) paste0("(1|", variable, ")")
}

fit_model <- function(formula_obj, dat, inference = FALSE, na_action = stats::na.omit) {
  if (!"|" %in% all.names(formula_obj)) {
    return(stats::lm(formula_obj, data = dat, na.action = na_action))
  }
  fit_lmer(formula_obj, dat, inference, na_action)
}

fixed_coefficients <- function(model) {
  if (inherits(model, "lm")) stats::coef(model) else lme4::fixef(model)
}

rank_deficient <- function(model) {
  if (inherits(model, "lm")) model$rank < length(stats::coef(model))
  else !is.null(attr(lme4::getME(model, "X"), "col.dropped"))
}

make_formula <- function(resp, fixed_terms, rand_terms) {
  fixed_terms <- fixed_terms[fixed_terms != ""]
  fixed_part <- if (length(fixed_terms) == 0) "1" else paste(fixed_terms, collapse = " + ")
  stats::as.formula(paste(resp, "~", paste(c(fixed_part, rand_terms), collapse = " + ")))
}

mk_sq <- function(x) {
  paste0("I(", x, "^2)")
}

build_interaction_terms <- function(x_vars) {
  if (length(x_vars) < 2) return(character(0))
  combn(x_vars, 2, FUN = function(z) paste(z, collapse = ":"), simplify = TRUE)
}

build_int_quad_terms <- function(x_vars) {
  lin_terms  <- x_vars
  int_terms  <- build_interaction_terms(x_vars)
  quad_terms <- mk_sq(x_vars)
  unique(c(lin_terms, int_terms, quad_terms))
}

fixed_formula <- function(formula) {
  if (requireNamespace("reformulas", quietly = TRUE)) {
    reformulas::nobars(formula)
  } else {
    lme4::nobars(formula)
  }
}

term_keys <- function(x) {
    vapply(strsplit(x, ":", fixed = TRUE), function(pair) paste(sort(pair), collapse = ":"),
           character(1), USE.NAMES = FALSE)
  }
