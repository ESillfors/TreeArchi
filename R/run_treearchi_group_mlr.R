#' Compare groups using a selected TreeArchi model
#'
#' Refits the selected terms once with a group intercept and specified
#' group interactions. No model selection is performed. Group differences
#' use pooled tertile means and the unweighted mean of the groups.
#' Intervals are conditional on selection. A cell with fewer than three
#' observations is marked as extrapolation.
#'
#' @inheritParams run_treearchi_sensitivity
#' @param predictor_vars Optional additional predictor columns for matching
#'   the complete-case sample. The selected main effects are included automatically.
#' @param selected_terms Required vector of fixed-effect labels from the main
#'   model (fit$model_result$selected$terms) or a CSV with a selected_terms column.
#' @param group_slopes Main effects with group-specific slopes. The default
#'   includes all selected main effects. Use character(0) for intercepts only.
#' @param group_extra_terms Selected squares or interactions, without the
#'   group prefix, whose coefficients may differ by group.
#' @param lmh_within_group Use within-group rather than pooled tertile means
#'   for per-group tables and figures. Within-group levels mix differences
#'   in relationships with differences in size distributions.
#' @param make_coef_plot Whether to plot coefficients.
#' @param make_group_lineplots Whether to draw group-specific effect lines.
#' @details Linear models use partial F-tests. Mixed models use Satterthwaite
#'   F-tests with lmerTest or likelihood-ratio tests otherwise.
#' @return Invisibly, a list with model, formula, data, fixed effects, group
#'   tests, local effects, pooled group differences and the output directory.
#' @examples
#' set.seed(21)
#' d <- data.frame(tls_id = 1:60, site = rep(c("A", "B"), 30), size = rnorm(60))
#' d$y <- d$size + rnorm(60)
#' path <- tempfile(fileext = ".csv")
#' write.csv(d, path, row.names = FALSE)
#' g <- run_treearchi_group_mlr(path, tempfile(), "y", "site", selected_terms = "size",
#'                               random_effect_var = NULL, log_vars = character(),
#'                               run_diagnostics = FALSE, make_coef_plot = FALSE)
#' g$group_tests
#' @export
run_treearchi_group_mlr <- function(data_path, out_base, response_var, group_var,
                                    predictor_vars = NULL, selected_terms,
                                    group_reference = NULL, random_effect_var = "genus",
                                    id_col = "tls_id", group_slopes = NULL,
                                    group_extra_terms = character(), lmh_within_group = TRUE,
                                    analysis_tag = "GROUP_MLR", run_diagnostics = TRUE,
                                    make_coef_plot = TRUE, make_group_lineplots = TRUE,
                                    log_vars = NULL) {
  spec <- group_spec(selected_terms, group_slopes, group_extra_terms)
  if (!is.logical(lmh_within_group) || length(lmh_within_group) != 1L || is.na(lmh_within_group)) {
    stop("lmh_within_group must be TRUE or FALSE.")
  }
  predictors <- union(predictor_vars, spec$predictors)
  paths <- set_analysis_paths(data_path, out_base)
  raw <- read_messy_csv(data_path)
  required <- unique(c(id_col, random_effect_var, group_var, response_var, predictors))
  missing <- setdiff(required, names(raw))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  raw <- tidyr::drop_na(raw[, required, drop = FALSE])
  groups <- factor(as.character(raw[[group_var]]))
  if (nlevels(groups) < 2L) stop("Group comparisons require at least two observed groups.")
  if (!is.null(group_reference)) groups <- stats::relevel(groups, ref = as.character(group_reference))
  stats::contrasts(groups) <- stats::contr.treatment(levels(groups))
  log_vars <- model_log_vars(unique(c(response_var, predictors)), log_vars)
  dat <- prepare_model_data(raw, response_var, predictors, center_response = FALSE, log_vars = log_vars)
  dat[[group_var]] <- groups
  if (!is.null(random_effect_var)) dat[[random_effect_var]] <- factor(raw[[random_effect_var]])
  dat[[id_col]] <- raw[[id_col]]

  group_terms <- c(spec$slopes, spec$extra)
  if (length(group_terms)) group_terms <- paste(group_var, group_terms, sep = ":")
  rand_terms <- random_intercept(random_effect_var)
  form <- make_formula(response_var, c(spec$terms, group_var, group_terms), rand_terms)
  model <- fit_model(form, dat, inference = TRUE, na_action = stats::na.fail)
  if (rank_deficient(model)) {
    stop("Rank-deficient group model. Check group sizes and the requested slopes and extra terms.")
  }
  tests <- group_term_tests(model, dat, group_var, response_var, rand_terms)
  tables <- group_effect_tables(model, dat, spec$terms, group_var, lmh_within_group)
  fixed <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)

  tag <- paste0(safe_filename(analysis_tag, 30), "_", safe_filename(response_var, 25),
                "_BY_", safe_filename(group_var, 25))
  out_root <- new_run_directory(paths$out_base, tag)
  dir_model <- file.path(out_root, "01_model")
  dir_coef <- file.path(out_root, "02_coefficients")
  dir_eff <- file.path(out_root, "03_group_local_effects")
  safe_write_csv(raw, file.path(dir_model, "DATA_USED_BEFORE_TRANSFORM.csv"))
  safe_write_csv(attr(dat, "transforms"), file.path(dir_model, "SHIFT_LOGSELECTIVE.csv"))
  safe_write_csv(dat, file.path(dir_model, "DATA_USED_AFTER_LOG_AND_CENTERING.csv"))
  safe_write_lines(capture.output(summary(model)), file.path(dir_model, "MODEL_SUMMARY.txt"))
  safe_write_lines(deparse(form), file.path(dir_model, "MODEL_FORMULA.txt"))
  safe_write_csv(tests, file.path(dir_model, "GROUP_TERM_TESTS.csv"))
  safe_write_csv(fixed, file.path(dir_coef, "TIDY_FIXED.csv"))
  if (!is.null(random_effect_var)) {
    safe_write_csv(broom.mixed::tidy(model, effects = "ran_pars", conf.int = TRUE),
                   file.path(dir_model, "TIDY_RANDOM.csv"))
  }
  safe_write_csv(tibble::tibble(AIC = stats::AIC(model), BIC = stats::BIC(model),
                                logLik = as.numeric(stats::logLik(model)), N = stats::nobs(model),
                                groups = paste(levels(groups), collapse = ", ")),
                 file.path(dir_model, "FIT_STATS.csv"))
  r2 <- if (inherits(model, "lm")) {
    data.frame(R2 = summary(model)$r.squared, adjusted_R2 = summary(model)$adj.r.squared)
  } else {
    tryCatch(as.data.frame(performance::r2_nakagawa(model)),
             error = function(e) data.frame(error = e$message))
  }
  safe_write_csv(r2, file.path(dir_model, "R2.csv"))
  safe_write_csv(tables$local, file.path(dir_eff, "ALL_GROUP_LOCAL_EFFECTS.csv"))
  safe_write_csv(tables$differences, file.path(dir_eff, "GROUP_DIFFERENCES.csv"))
  for (part in split(tables$local, tables$local$effect_id)) {
    name <- safe_filename(part$effect_id[1])
    safe_write_csv(part, file.path(dir_eff, paste0(name, ".csv")))
    if (make_group_lineplots && part$effect_type[1] == "interaction") {
      save_group_lines(part, group_var, file.path(out_root, "05_group_lineplots", paste0(name, ".png")))
    }
  }
  if (make_coef_plot) {
    p <- ggplot2::ggplot(fixed, ggplot2::aes(.data$estimate, stats::reorder(.data$term, .data$estimate))) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      ggplot2::geom_segment(ggplot2::aes(x = .data$conf.low, xend = .data$conf.high,
                                         yend = stats::reorder(.data$term, .data$estimate))) +
      ggplot2::geom_point(colour = "#664B97", size = 2.5) +
      ggplot2::labs(x = "Fixed effect (95% CI)", y = NULL) +
      ggplot2::theme_minimal(base_size = 13)
    safe_ggsave(file.path(dir_coef, "GROUP_COEFFICIENTS.png"), p, 11, max(5, .32 * nrow(fixed)))
  }
  if (run_diagnostics) {
    make_diag_plots_lmm(model, dat, label_term(response_var), file.path(out_root, "04_diagnostics"), id_col)
  }
  safe_write_lines(c(
    paste("Data path", data_path), paste("Model", paste(deparse(form), collapse = " ")),
    paste("Reference group", levels(groups)[1]), paste("lmh_within_group =", lmh_within_group),
    "Within-group levels mix differences in relationships with differences in size distributions.",
    "Group differences use pooled levels and the equally weighted mean across groups.",
    "Intervals are conditional on the selected model. Fewer than three trees indicates extrapolation."
  ), file.path(out_root, "RUN_INFO.txt"))
  invisible(list(model = model, formula = form, data = dat, fixed_effects = fixed,
                 group_tests = tests, local_effects = tables$local,
                 group_differences = tables$differences, out_root = out_root))
}
