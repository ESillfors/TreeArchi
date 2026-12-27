library(TreeArchi)

# No random-intercept column is present in this data set.
set.seed(302)
n <- 96L
d <- data.frame(tls_id = seq_len(n), site = rep(c("A", "B"), n / 2),
                x = rnorm(n), z = rnorm(n))
d$y <- d$x + 2 * d$z + 0.6 * d$x * d$z + rnorm(n, sd = 0.25)
s <- run_treearchi_subsampling(d, "y", "x", "z", .1, reps = 2,
                               random_effect_var = NULL, by_group = "site")
stopifnot(all(is.finite(as.matrix(s$replicates))))
i <- s$indices[[1]]
ref <- lm(y ~ x + z, d[i, ])
stopifnot(abs(BIC(ref) - s$replicates$main_effects_bic[1]) < 1e-8)

if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  path <- tempfile(fileext = ".csv")
  write.csv(d, path, row.names = FALSE)
  fit <- run_treearchi_mlr(path, tempfile(), "y", "x", "z", random_effect_var = NULL, audit = TRUE)
  m <- fit$selected_model
  ref <- lm(formula(m), fit$data_used)
  diag <- read.csv(file.path(fit$output_root, "audit", "diagnostic_values.csv"))
  stopifnot(inherits(m, "lm"), inherits(fit$model_result$full_model, "lm"),
            isTRUE(all.equal(coef(m), coef(ref))), identical(BIC(m), BIC(ref)),
            "x" %in% fit$model_result$selected$terms, all(is.finite(fit$local_effects$se)),
            isTRUE(all.equal(diag$.stdres, unname(residuals(m) / sigma(m)))))

  g <- run_treearchi_group_mlr(path, tempfile(), "y", "site", selected_terms = c("x", "z"),
                               random_effect_var = NULL, make_coef_plot = FALSE)
  stopifnot(inherits(g$model, "lm"), all(is.finite(g$group_differences$se)),
            all(g$group_tests$method == "Partial F"), nrow(g$group_tests) == 3L,
            !file.exists(file.path(g$out_root, "01_model", "TIDY_RANDOM.csv")))
  reduced <- lm(y ~ x + z + site + site:z, g$data)
  expected <- anova(reduced, g$model)$F[2]
  stopifnot(isTRUE(all.equal(expected, g$group_tests$statistic[g$group_tests$term == "x:site"])))

  sens <- run_treearchi_sensitivity(path, tempfile(), "y", "site", trim_vars = "z",
                                    target_groups = "A", trim_props = .1, trim_tails = "upper",
                                    selected_terms = c("x", "z"), random_effect_var = NULL,
                                    run_diagnostics = FALSE, create_summary_outputs = FALSE)
  stopifnot(nrow(sens$status) == 2, all(sens$status$fit_ok))
}
