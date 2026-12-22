# Backward BIC and optional strong-hierarchy beam search for LMM fixed effects (BIC, ML).
#
# Moved from the standalone AmazonFACE analysis script
# ("GENERAL FAST LMM PIPE (BIC-only), STRONG HIERARCHY + BEAM BIC").
# The search algorithm is unchanged; only global settings, inline tests and
# dataset-specific checks were removed.

#' Check strong hierarchy of a set of fixed-effect terms
#'
#' Every variable that appears in an interaction (`x:y`) or a squared term
#' (`I(x^2)`) must also be present as a main effect, and all forced terms
#' must be present.
#'
#' @param fixed_terms Character vector of term labels.
#' @param forced Character vector of terms that must always be present.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
hierarchy_ok <- function(fixed_terms, forced = character()) {
  if (!all(forced %in% fixed_terms)) return(FALSE)
  interactions <- fixed_terms[grepl(":", fixed_terms, fixed = TRUE)]
  int_parents <- unique(unlist(strsplit(interactions, ":", fixed = TRUE), use.names = FALSE))
  compact <- gsub("[[:space:]]", "", fixed_terms)
  squares <- compact[grepl("^I\\(.+\\^2\\)$", compact)]
  square_parents <- sub("^I\\((.+)\\^2\\)$", "\\1", squares)
  all(c(int_parents, square_parents) %in% fixed_terms)
}

#' Can a term be dropped without breaking strong hierarchy?
#' @keywords internal
#' @noRd
can_drop_hierarchical <- function(term, all_terms, forced) {
  !(term %in% forced) && hierarchy_ok(setdiff(all_terms, term), forced)
}

#' Backward BIC and optional strong-hierarchy beam search on BIC
#'
#' Starts from the full model and explores single-term deletions. The default
#' follows the best improving deletion, protecting only the forced terms. At each depth only deletions
#' that strictly improve BIC are kept; the `beam_width` best models within
#' `bic_window` BIC units of the best one are carried forward. The search is
#' bounded and not exhaustive. Both the search and the final fit use ML.
#'
#' @param dat Data frame on the analysis scale (already transformed/centred).
#' @param resp Response column name.
#' @param forced Terms that are never dropped (size control).
#' @param candidates Candidate fixed-effect terms.
#' @param rand_terms Random-effect part, e.g. `"(1|genus)"`.
#' @param beam_width Number of models kept per depth (integer >= 1).
#' @param bic_window Models within this many BIC units of the best one at a
#'   depth are eligible for the beam.
#' @param out_dir Folder for audit files; `NULL` writes nothing.
#' @param inference Refit the selected model with lmerTest (if installed).
#' @param verbose Print progress.
#' @param hierarchy Protect just the forced variables or also all lower-order terms.
#' @param tol Numerical tolerance for BIC comparisons.
#' @return A list with `model`, `terms`, `history`, `BIC`, `unique_fits`,
#'   `failed_fits`, `singular`, `beam_width` and `bic_window`.
#' @keywords internal
#' @noRd
select_hierarchical_beam <- function(dat, resp, forced, candidates, rand_terms,
                                     beam_width = 1L, bic_window = 2,
                                     out_dir = NULL, inference = TRUE,
                                     verbose = FALSE, tol = 1e-9,
                                     hierarchy = c("none", "strong")) {
  hierarchy <- match.arg(hierarchy)
  search <- if (beam_width == 1L) "backward BIC (beam width 1)" else
    sprintf("beam BIC (beam width %s, window %s)", beam_width, bic_window)
  stopifnot(length(beam_width) == 1L, is.finite(beam_width),
            beam_width >= 1, beam_width == as.integer(beam_width),
            length(bic_window) == 1L, is.finite(bic_window), bic_window >= 0)
  write_outputs <- !is.null(out_dir)
  if (write_outputs) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  full_form <- make_formula(resp, unique(c(forced, candidates)), rand_terms)
  full_terms <- attr(stats::terms(fixed_formula(full_form)), "term.labels")
  if (hierarchy == "strong" && !hierarchy_ok(full_terms, forced)) {
    stop("The full starting model does not satisfy strong hierarchy.")
  }

  cache <- new.env(hash = TRUE, parent = emptyenv())
  canonical <- function(z) full_terms[full_terms %in% z]
  model_key <- function(z) paste(c("m", which(full_terms %in% z)), collapse = "_")

  # Every unique fit is logged, including failures and singular fits.
  evaluate <- function(z) {
    z <- canonical(z)
    key <- model_key(z)
    if (exists(key, cache, inherits = FALSE)) return(get(key, cache, inherits = FALSE))
    fit_warnings <- character()
    err <- NULL
    fit <- tryCatch(withCallingHandlers(
      suppressMessages(fit_lmer(make_formula(resp, z, rand_terms), dat,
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
      singular <- lme4::isSingular(fit)
      conv <- fit@optinfo$conv
      conv_messages <- as.character(unlist(conv$lme4$messages))
      # A zero random-effect variance is reported, not silently discarded.
      non_singular_messages <- conv_messages[!grepl("boundary \\(singular\\) fit", conv_messages, ignore.case = TRUE)]
      opt_ok <- is.null(conv$opt) || all(conv$opt == 0)
      lme4_code_ok <- is.null(conv$lme4$code) || all(conv$lme4$code == 0) ||
        (singular && length(conv_messages) > 0L && length(non_singular_messages) == 0L)
      rank_ok <- is.null(attr(lme4::getME(fit, "X"), "col.dropped"))
      details <- c(details, conv_messages)
      status <- if (stats::nobs(fit) != nrow(dat)) "different_N"
        else if (!rank_ok) "rank_deficient"
        else if (!opt_ok || !lme4_code_ok || length(non_singular_messages) > 0L) "nonconverged"
        else "ok"
      if (identical(status, "ok")) {
        bic <- stats::BIC(fit)
        if (!is.finite(bic)) { bic <- Inf; status <- "nonfinite_BIC" }
      }
    }
    result <- list(BIC = bic, status = status, singular = singular,
                   details = paste(unique(details), collapse = " | "), terms = z)
    assign(key, result, cache)
    result
  }

  audit_table <- function() {
    ks <- sort(ls(cache, all.names = TRUE))
    dplyr::bind_rows(lapply(ks, function(k) {
      z <- get(k, cache, inherits = FALSE)
      tibble::tibble(model_key = k, BIC = z$BIC, status = z$status,
                     singular = z$singular, details = z$details,
                     terms = paste(z$terms, collapse = " + "))
    }))
  }

  full <- evaluate(full_terms)
  if (!is.finite(full$BIC)) {
    if (write_outputs) safe_write_csv(audit_table(), file.path(out_dir, "MODEL_FIT_AUDIT.csv"))
    stop("Full starting model is invalid: ", full$status, ". ", full$details)
  }

  start <- list(terms = full_terms, BIC = full$BIC, path = character(), path_bic = full$BIC)
  beam <- list(start)
  best <- start
  depth <- 0L
  depth_history <- tibble::tibble(depth = 0L, retained_models = 1L,
                                  improving_candidates = 1L, best_BIC = full$BIC,
                                  best_BIC_overall = full$BIC, unique_fits = 1L)
  candidate_history <- list()

  repeat {
    depth <- depth + 1L
    children <- list()
    for (node in beam) {
      allowed <- setdiff(node$terms, forced)
      if (hierarchy == "strong") {
        allowed <- allowed[vapply(allowed, can_drop_hierarchical, logical(1),
                                  all_terms = node$terms, forced = forced)]
      }
      for (term in allowed) {
        z <- canonical(setdiff(node$terms, term))
        value <- evaluate(z)$BIC
        # Only strictly BIC-improving deletions are explored.
        if (!is.finite(value) || value >= node$BIC - tol) next
        key <- model_key(z)
        child <- list(terms = z, BIC = value, path = c(node$path, term),
                      path_bic = c(node$path_bic, value))
        if (is.null(children[[key]])) children[[key]] <- child
        if (value < best$BIC - tol) best <- child
      }
    }
    if (length(children) == 0L) break
    scores <- vapply(children, function(z) z$BIC, numeric(1))
    ord <- if (beam_width == 1L) order(scores) else order(scores, names(children))
    children <- children[ord]
    scores <- scores[ord]
    keep <- utils::head(which(scores <= scores[1L] + bic_window + tol), beam_width)
    beam <- children[keep]
    candidate_history[[depth]] <- tibble::tibble(
      depth = depth, rank = seq_along(children), BIC = unname(scores),
      delta_BIC_at_depth = unname(scores - scores[1L]),
      retained = seq_along(children) %in% keep,
      last_dropped = vapply(children, function(z) utils::tail(z$path, 1L), character(1)),
      terms = vapply(children, function(z) paste(z$terms, collapse = " + "), character(1)))
    depth_history <- dplyr::bind_rows(depth_history, tibble::tibble(
      depth = depth, retained_models = length(beam), improving_candidates = length(children),
      best_BIC = scores[1L], best_BIC_overall = best$BIC, unique_fits = length(ls(cache))))
    if (verbose) {
      message("Beam depth ", depth, " | ", length(beam), " paths | best BIC ",
              round(best$BIC, 5), " | unique fits ", length(ls(cache)))
    }
  }

  status <- vapply(ls(cache, all.names = TRUE),
                   function(k) get(k, cache, inherits = FALSE)$status, character(1))
  n_failed <- sum(status != "ok")

  if (write_outputs) {
    audit <- audit_table()
    safe_write_csv(audit, file.path(out_dir, "MODEL_FIT_AUDIT.csv"))
    safe_write_csv(depth_history, file.path(out_dir, "BEAM_HISTORY.csv"))
    candidates <- if (length(candidate_history)) dplyr::bind_rows(candidate_history) else
      tibble::tibble(depth = integer(), rank = integer(), BIC = numeric(), delta_BIC_at_depth = numeric(),
                     retained = logical(), last_dropped = character(), terms = character())
    safe_write_csv(candidates, file.path(out_dir, "IMPROVING_CANDIDATES.csv"))
    near_best <- audit[audit$status == "ok" & audit$BIC <= best$BIC + bic_window + tol, , drop = FALSE]
    near_best$delta_BIC <- near_best$BIC - best$BIC
    near_best <- near_best[order(near_best$BIC, near_best$model_key), , drop = FALSE]
    safe_write_csv(near_best, file.path(out_dir, "NEAR_BEST_MODELS.csv"))
  }
  if (n_failed > 0) {
    warning(n_failed, " candidate models failed or did not converge and were excluded",
            if (write_outputs) " (see MODEL_FIT_AUDIT.csv)" else "", "; search coverage is limited.")
  }

  # Refit for inference only after selection; search and final fit both use ML.
  final_model <- fit_lmer(make_formula(resp, best$terms, rand_terms), dat,
                          inference = inference, na_action = stats::na.fail)
  final_terms <- attr(stats::terms(fixed_formula(stats::formula(final_model))), "term.labels")
  # R may reverse an interaction after a parent is removed.
  stopifnot(setequal(term_keys(final_terms), term_keys(best$terms)), all(forced %in% final_terms),
            hierarchy == "none" || hierarchy_ok(final_terms, forced),
            stats::nobs(final_model) == nrow(dat),
            isTRUE(all.equal(stats::BIC(final_model), best$BIC, tolerance = 1e-6)))
  if (lme4::isSingular(final_model)) {
    warning("Selected model is singular; inspect the random-effect specification before interpretation.")
  }

  path_terms <- vapply(seq.int(0L, length(best$path)), function(i) {
    paste(setdiff(full_terms, utils::head(best$path, i)), collapse = " + ")
  }, character(1))
  history <- tibble::tibble(step = seq.int(0L, length(best$path)),
                            dropped = c("FULL MODEL", best$path), criterion = "BIC",
                            crit_value = best$path_bic, terms_remaining = path_terms)

  if (write_outputs) {
    saveRDS(final_model, file.path(out_dir, "FINAL_MODEL.rds"))
    safe_write_lines(c(
      paste("Formula:", paste(deparse(stats::formula(final_model)), collapse = " ")),
      paste("N:", stats::nobs(final_model)),
      paste("BIC:", stats::BIC(final_model)),
      paste("Forced:", paste(forced, collapse = ", ")),
      paste("Search:", search),
      paste("Hierarchy:", hierarchy),
      paste("Beam width:", beam_width),
      paste("BIC window:", bic_window),
      paste("Singular:", lme4::isSingular(final_model)),
      "Search is bounded and not exhaustive; only BIC-improving deletions are explored.",
      "Intervals and p-values from the final fit are conditional on model selection.",
      utils::capture.output(final_model@optinfo$conv)),
      file.path(out_dir, "SELECTION_CHECK.txt"))
  }

  list(model = final_model, terms = final_terms, history = history,
       BIC = stats::BIC(final_model), unique_fits = length(status),
       failed_fits = n_failed, singular = lme4::isSingular(final_model),
       beam_width = beam_width, bic_window = bic_window,
       hierarchy = hierarchy, search = search)
}
