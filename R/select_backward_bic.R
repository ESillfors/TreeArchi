# Try every single-term deletion on the same rows, keeping the size control.
select_backward_bic <- function(dat, resp, forced, candidates, rand_terms,
                                out_dir = NULL, inference = TRUE, tol = 1e-9) {
  search <- "backward BIC"
  write_outputs <- !is.null(out_dir)
  if (write_outputs) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  full_form <- make_formula(resp, unique(c(forced, candidates)), rand_terms)
  full_terms <- attr(stats::terms(fixed_formula(full_form)), "term.labels")
  audit <- list()
  evaluate <- function(z) {
    fit_warnings <- character()
    err <- NULL
    fit <- tryCatch(withCallingHandlers(
      suppressMessages(fit_model(make_formula(resp, z, rand_terms), dat,
                                inference = FALSE, na_action = stats::na.fail)),
      warning = function(w) {
        fit_warnings <<- c(fit_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) { err <<- conditionMessage(e); NULL })
    bic <- Inf
    status <- "fit_error"
    singular <- NA
    details <- c(err, fit_warnings)
    if (!is.null(fit)) {
      converged <- TRUE
      if (inherits(fit, "merMod")) {
        singular <- lme4::isSingular(fit)
        conv <- fit@optinfo$conv
        conv_messages <- as.character(unlist(conv$lme4$messages))
        # A zero random-effect variance is reported, not silently discarded.
        non_singular_messages <- conv_messages[!grepl("boundary \\(singular\\) fit", conv_messages, ignore.case = TRUE)]
        opt_ok <- is.null(conv$opt) || all(conv$opt == 0)
        lme4_code_ok <- is.null(conv$lme4$code) || all(conv$lme4$code == 0) ||
          (singular && length(conv_messages) > 0L && length(non_singular_messages) == 0L)
        details <- c(details, conv_messages)
        converged <- opt_ok && lme4_code_ok && !length(non_singular_messages)
      }
      status <- if (stats::nobs(fit) != nrow(dat)) "different_N"
        else if (rank_deficient(fit)) "rank_deficient"
        else if (!converged) "nonconverged"
        else "ok"
      if (identical(status, "ok")) {
        bic <- stats::BIC(fit)
        if (!is.finite(bic)) { bic <- Inf; status <- "nonfinite_BIC" }
      }
    }
    audit[[length(audit) + 1L]] <<- list(
      BIC = bic, status = status, singular = singular,
      details = paste(unique(details), collapse = " | "), terms = paste(z, collapse = " + "))
    bic
  }

  active <- full_terms
  best <- evaluate(active)
  save_audit <- function() {
    if (write_outputs) safe_write_csv(dplyr::bind_rows(audit), file.path(out_dir, "MODEL_FIT_AUDIT.csv"))
  }
  if (!is.finite(best)) {
    save_audit()
    stop("Full starting model is invalid: ", audit[[1]]$status, ". ", audit[[1]]$details)
  }

  dropped <- "FULL MODEL"
  scores <- best
  repeat {
    allowed <- setdiff(active, forced)
    if (!length(allowed)) break
    trial <- vapply(allowed, function(term) evaluate(setdiff(active, term)), numeric(1))
    i <- which.min(trial)
    if (trial[i] >= best - tol) break
    best <- unname(trial[i])
    active <- setdiff(active, allowed[i])
    dropped <- c(dropped, allowed[i])
    scores <- c(scores, best)
  }
  save_audit()
  n_failed <- sum(vapply(audit, function(x) x$status != "ok", logical(1)))
  if (n_failed > 0) {
    warning(n_failed, " candidate models failed or did not converge and were excluded",
            if (write_outputs) " (see MODEL_FIT_AUDIT.csv)" else "", "; search coverage is limited.")
  }

  # Refit for inference only after selection; search and final fit both use ML.
  final_model <- fit_model(make_formula(resp, active, rand_terms), dat,
                          inference = inference, na_action = stats::na.fail)
  final_terms <- attr(stats::terms(fixed_formula(stats::formula(final_model))), "term.labels")
  # R may reverse an interaction after a parent is removed.
  stopifnot(setequal(term_keys(final_terms), term_keys(active)), all(forced %in% final_terms),
            stats::nobs(final_model) == nrow(dat),
            isTRUE(all.equal(stats::BIC(final_model), best, tolerance = 1e-6)))
  singular <- if (inherits(final_model, "merMod")) lme4::isSingular(final_model) else NA
  if (isTRUE(singular)) {
    warning("Selected model is singular; inspect the random-effect specification before interpretation.")
  }

  history <- tibble::tibble(
    step = seq_along(scores) - 1L, dropped = dropped, criterion = "BIC", crit_value = scores,
    terms_remaining = vapply(seq_along(scores), function(i) {
      paste(setdiff(full_terms, dropped[seq_len(i)]), collapse = " + ")
    }, character(1)))

  if (write_outputs) {
    saveRDS(final_model, file.path(out_dir, "FINAL_MODEL.rds"))
    safe_write_lines(c(
      paste("Formula:", paste(deparse(stats::formula(final_model)), collapse = " ")),
      paste("N:", stats::nobs(final_model)),
      paste("BIC:", stats::BIC(final_model)),
      paste("Forced:", paste(forced, collapse = ", ")),
      paste("Search:", search),
      if (!is.na(singular)) paste("Singular:", singular),
      "Intervals and p-values from the final fit are conditional on model selection.",
      if (inherits(final_model, "merMod")) utils::capture.output(final_model@optinfo$conv)),
      file.path(out_dir, "SELECTION_CHECK.txt"))
  }

  list(model = final_model, terms = final_terms, history = history,
       BIC = stats::BIC(final_model), unique_fits = length(audit),
       failed_fits = n_failed, singular = singular,
       search = search)
}
