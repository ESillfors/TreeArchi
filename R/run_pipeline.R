#' Run the main TreeArchi MLR workflow
#'
#' Start with all main effects, squares and pairwise interactions. At each
#' step remove the term that lowers BIC most, until no deletion improves it.
#' Only the size control is protected.
#' @inheritParams run_treearchi_sensitivity
#' @param forced_var Column retained for size control.
#' @param audit Add the fitted model, search records and diagnostic values to audit/.
#' @param fig_format Save both figures as PNG (default) or PDF.
#' @param label_n Number of observations to label in diagnostics.
#' @details The model uses complete rows and centres the transformed columns.
#'   Logged columns with non-positive values are shifted by the absolute
#'   minimum plus 1e-6. The transformations are recorded in model_info.csv.
#'   The selected model's intervals do not account for selection uncertainty.
#' @return A list including selected_model, data_used, transforms, diagnostics,
#'   local_effects, local_effect_lineplots and the output_root directory.
#' @seealso [run_treearchi_subsampling()], [run_treearchi_bootstrap()]
#' @examples
#' set.seed(42)
#' trees <- data.frame(tls_id = 1:80, size = runif(80, 1, 5), angle = rnorm(80))
#' trees$area <- log(trees$size) + trees$angle + rnorm(80)
#' path <- tempfile(fileext = ".csv")
#' write.csv(trees, path, row.names = FALSE)
#' fit <- run_treearchi_mlr(path, tempfile(), "area", "size", "angle",
#'                          random_effect_var = NULL, log_vars = "size")
#' fit$model_result$selected$terms
#' @export
run_treearchi_mlr <- function(data_path,
                              out_base,
                              response_var,
                              forced_var,
                              predictor_vars,
                              random_effect_var = "genus",
                              id_col = "tls_id",
                              analysis_tag = "TREEARCHI_MLR",
                              audit = FALSE, fig_format = c("png", "pdf"),
                              label_n = 5, log_vars = NULL) {

  fig_format <- match.arg(fig_format)
  if (!is.logical(audit) || length(audit) != 1L || is.na(audit)) stop("Set audit to TRUE or FALSE.")
  paths <- set_analysis_paths(data_path, out_base)

  run_tag <- paste0(
    safe_filename(analysis_tag, 25), "_",
    safe_filename(response_var, 25), "_FORCED_",
    safe_filename(forced_var, 25)
  )

  out_root <- new_run_directory(paths$out_base, run_tag)

  audit_dir <- if (audit) file.path(out_root, "audit")
  dat_raw <- read_messy_csv(paths$data_path)

  needed <- unique(c(response_var, forced_var, predictor_vars, random_effect_var, id_col))
  missing_vars <- setdiff(needed, names(dat_raw))

  if (length(missing_vars) > 0) {
    stop("Missing variables in data: ", paste(missing_vars, collapse = ", "))
  }

  dat0 <- dat_raw[, needed, drop = FALSE]
  dat0 <- tidyr::drop_na(dat0)

  rand_terms <- random_intercept(random_effect_var)

  dat_model <- prepare_model_data(
    df = dat0,
    response = response_var,
    predictors = unique(c(forced_var, predictor_vars)),
    log_vars = model_log_vars(unique(c(response_var, forced_var, predictor_vars)), log_vars)
  )

  if (!is.null(random_effect_var)) dat_model[[random_effect_var]] <- dat0[[random_effect_var]]
  dat_model[[id_col]] <- dat0[[id_col]]

  model_res <- run_interaction_quadratic_bic(
    datQ = dat_model,
    response = response_var,
    forced_var = forced_var,
    x_vars = predictor_vars,
    rand_terms = rand_terms,
    out_dir = audit_dir
  )

  selected <- model_res$selected
  selected_model <- selected$model
  fixed_effects <- broom.mixed::tidy(selected_model, effects = "fixed", conf.int = TRUE)
  model_info <- tibble::tibble(
    response_var = response_var, forced_var = forced_var,
    random_effect_var = if (is.null(random_effect_var)) NA_character_ else random_effect_var,
    id_col = id_col, N = stats::nobs(selected_model), BIC = selected$BIC,
    selected_terms = paste(selected$terms, collapse = " + "),
    search = selected$search
  )
  transforms <- attr(dat_model, "transforms")
  info <- dplyr::bind_cols(model_info, transforms)
  safe_write_csv(info, file.path(out_root, "model_info.csv"))
  safe_write_csv(fixed_effects, file.path(out_root, "fixed_effects.csv"))
  safe_write_lines(capture.output(summary(selected_model)), file.path(out_root, "model_summary.txt"))
  if (audit) safe_write_csv(selected$history, file.path(audit_dir, "selection_history.csv"))

  local_effects <- compute_local_effects_table(selected_model, dat_model)
  safe_write_csv(local_effects, file.path(out_root, "local_effects.csv"))
  panels <- local_effect_panels(local_effects, transforms, response_var)
  safe_ggsave(file.path(out_root, paste0("local_effects.", fig_format)), panels$plot,
              panels$width, panels$height, dpi = 180, limitsize = FALSE)
  diagnostics <- make_diag_plots_lmm(selected_model, dat_model, label_term(response_var),
                                     out_root, id_col, label_n, fig_format, audit_dir)
  list(output_root = out_root, data_used = dat_model, model_result = model_res,
       selected_model = selected_model, fixed_effects = fixed_effects,
       local_effects = local_effects, local_effect_lineplots = panels$plot,
       diagnostics = diagnostics, model_info = model_info, transforms = transforms)
}
