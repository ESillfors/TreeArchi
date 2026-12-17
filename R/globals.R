#' @importFrom magrittr %>%
#' @importFrom stats as.formula ave model.frame model.matrix model.response na.omit
#' @importFrom utils capture.output combn read.table
NULL

# Column references and tidy evaluation symbols in dplyr and ggplot2 calls.
utils::globalVariables(c(
  ":=", ".absstd", ".cooks", ".data", ".fitted", ".id", ".leverage", ".resid",
  ".sqrt_abs_stdres", ".sqrtabsstd", ".stdres", ".theoretical", "alpha_val",
  "case_label", "case_label_panel", "conf.high", "conf.low", "crit", "estimate",
  "estimate_for_order", "flip", "focal_class", "focal_clean", "focal_mean",
  "focal_pretty", "focal_var", "group_level", "high_local_beta", "linewidth_val",
  "local_beta", "low_local_beta", "lower", "mean_abs_target_change", "median_sim",
  "mid_local_beta", "ok", "overall_local_beta", "p.value", "p_label", "p_x", "part1",
  "part2", "partner_class", "partner_clean", "partner_mean", "partner_pretty",
  "partner_rank", "partner_var", "raw_slope", "term", "term_label", "term_pretty",
  "term_type", "theoretical", "trim_tail", "upper", "value", "x_adjusted", "x_high",
  "x_low", "x_mid", "x_overall", "x_raw"
))

set_analysis_paths <- function(data_path, out_base) {

  if (!file.exists(data_path)) {
    stop("Data file not found: ", data_path)
  }

  if (!dir.exists(out_base)) {
    dir.create(out_base, recursive = TRUE)
  }

  list(
    data_path = data_path,
    out_base = out_base
  )
}
