library(TreeArchi)

set.seed(379)
n <- 100
d <- data.frame(tls_id = seq_len(n), site = rep(c("A", "B"), each = 50),
                tree_height_m = runif(n, 5, 25), angle = runif(n, 1, 50))
d$y <- 2 * log(d$angle) + d$tree_height_m + rnorm(n)
vars <- c("y", "tree_height_m", "angle")
logs <- TreeArchi:::model_log_vars
stopifnot(identical(logs(vars, NULL), "tree_height_m"),
          identical(logs(vars, character()), character()),
          inherits(try(logs(vars, "bad"), silent = TRUE), "try-error"))
printed <- capture.output(
  s <- run_treearchi_subsampling(d, "y", "tree_height_m", "angle", 0, reps = 2,
                                 random_effect_var = NULL, log_vars = "angle"),
  type = "message")
stopifnot(identical(printed, c("Logged: angle", "Not logged: y, tree_height_m")),
          all(abs(s$replicates$main_effects_bic - BIC(lm(y ~ tree_height_m + log(angle), d))) < 1e-8))

if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  path <- tempfile(fileext = ".csv")
  write.csv(d, path, row.names = FALSE)
  fit <- run_treearchi_mlr(path, tempfile(), "y", "tree_height_m", "angle",
                            random_effect_var = NULL, log_vars = "angle")
  stopifnot(identical(fit$transforms$logged, c(FALSE, FALSE, TRUE)),
            isTRUE(all.equal(fit$data_used$angle, log(d$angle) - mean(log(d$angle)))),
            isTRUE(all.equal(fit$data_used$tree_height_m, d$tree_height_m - mean(d$tree_height_m))))
  sens <- run_treearchi_sensitivity(path, tempfile(), "y", "site", trim_vars = "angle",
                                    selected_terms = c("tree_height_m", "angle"), trim_props = 0,
                                    target_groups = "A", trim_tails = "upper", log_vars = "angle",
                                    random_effect_var = NULL, run_diagnostics = FALSE,
                                    create_summary_outputs = FALSE)
  records <- list.files(sens$output_root, "^SHIFT_LOGSELECTIVE[.]csv$", recursive = TRUE,
                        full.names = TRUE)
  stopifnot(all(sens$status$fit_ok), length(records) == 1L)
  log_table <- read.csv(records)
  stopifnot(identical(log_table$variable[log_table$logged], "angle"))
}
