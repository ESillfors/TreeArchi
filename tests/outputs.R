library(TreeArchi)

# Full integration checks run locally and on the CI matrix.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  set.seed(251)
  n <- 100L
  d <- data.frame(tls_id = seq_len(n), genus = rep(1:10, 10), tree_height_m = exp(rnorm(n)),
                  tree_vol_m3 = exp(rnorm(n)))
  d$projected_area_m2 <- exp(log(d$tree_height_m) * log(d$tree_vol_m3) +
                               d$genus / 10 + rnorm(n, sd = .1))
  path <- tempfile(fileext = ".csv")
  write.csv(d, path, row.names = FALSE)
  fit <- function(...) run_treearchi_mlr(path, tempfile(), "projected_area_m2", "tree_vol_m3",
                                          "tree_height_m", ...)
  plain <- fit()
  expected <- c("model_summary.txt", "model_info.csv", "fixed_effects.csv", "local_effects.csv",
                "local_effects.png", "diagnostics.png")
  stopifnot(setequal(list.files(plain$output_root), expected))
  checked <- fit(audit = TRUE, fig_format = "pdf")
  audit <- file.path(checked$output_root, "audit")
  stopifnot(setequal(list.files(checked$output_root), c("audit", sub("png$", "pdf", expected))),
            setequal(list.files(audit), c("FINAL_MODEL.rds", "MODEL_FIT_AUDIT.csv",
                    "IMPROVING_CANDIDATES.csv", "BEAM_HISTORY.csv", "selection_history.csv",
                    "NEAR_BEST_MODELS.csv", "SELECTION_CHECK.txt", "diagnostic_values.csv")),
            all(c("Search: backward BIC (beam width 1)", "Hierarchy: none") %in%
                  readLines(file.path(audit, "SELECTION_CHECK.txt"))))
  info <- read.csv(file.path(plain$output_root, "model_info.csv"))
  stopifnot(nrow(info) == 3, all(info$logged), all(info$N == n), all(info$hierarchy == "none"))

  diagnostic <- read.csv(file.path(audit, "diagnostic_values.csv"))
  stopifnot(isTRUE(all.equal(diagnostic$.stdres, unname(residuals(checked$selected_model, scaled = TRUE)))),
            !isTRUE(all.equal(diagnostic$.stdres, diagnostic$.resid)),
            nrow(plain$local_effects) == 18L,
            all(plain$local_effects$extrapolation == (plain$local_effects$n_cell < 3)),
            any(with(plain$local_effects, focal_var == "tree_vol_m3" & partner_var == "tree_height_m")))

  for (v in unique(plain$local_effects$focal_var)) {
    cells <- subset(plain$local_effects, focal_var == v)
    slopes <- TreeArchi:::surface_values(plain, v, cells$partner_var[1],
                                         cells$focal_mean, cells$partner_mean, "effect")
    stopifnot(isTRUE(all.equal(slopes, cells$local_beta, tolerance = 1e-10)))
  }
  if (requireNamespace("htmlwidgets", quietly = TRUE) && requireNamespace("plotly", quietly = TRUE)) {
    p <- plot_treearchi_surface3d(plain, "tree_height_m", "tree_vol_m3", n = 15)
    pred <- plot_treearchi_surface3d(plain, "tree_height_m", "tree_vol_m3", type = "prediction", n = 15)
    stopifnot(inherits(p, "plotly"), inherits(pred, "plotly"),
              anyNA(plotly::plotly_build(p)$x$data[[1]]$z))
  }
}
