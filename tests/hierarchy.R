library(TreeArchi)

hierarchy_ok <- TreeArchi:::hierarchy_ok
can_drop <- TreeArchi:::can_drop_hierarchical
select_beam <- TreeArchi:::select_hierarchical_beam
local_effect_ci <- TreeArchi:::local_effect_ci
local_effect_diff <- TreeArchi:::local_effect_diff

# Strong hierarchy covers interactions and squared terms.
stopifnot(!hierarchy_ok(c("x:y", "x")),
          !hierarchy_ok(c("I(x^2)", "y")),
          hierarchy_ok(c("x", "y", "x:y", "I(x^2)")),
          !hierarchy_ok(c("x", "y"), forced = "z"),
          !can_drop("x", c("x", "I(x^2)"), character()),
          !can_drop("y", c("x", "y", "x:y"), character()),
          can_drop("I(x^2)", c("x", "I(x^2)"), character()),
          can_drop("x:y", c("x", "y", "x:y"), character()),
          !can_drop("x", c("x", "y"), "x"))

# Simulated data with a known curved, interacting structure.
set.seed(42)
n <- 240
d <- data.frame(g = factor(sample(sprintf("g%02d", 1:12), n, TRUE)),
                x = rnorm(n), z = rnorm(n), u = rnorm(n))
d$y <- 0.6 * d$x + 0.4 * d$z - 0.3 * d$x^2 + 0.35 * d$x * d$z +
  stats::rnorm(12, 0, 0.3)[d$g] + rnorm(n, 0, 0.4)

terms_full <- c("x", "z", "u", "x:z", "x:u", "z:u", "I(x^2)", "I(z^2)", "I(u^2)")
sel <- select_beam(d, "y", forced = "x", candidates = setdiff(terms_full, "x"),
                   rand_terms = "(1|g)", beam_width = 10L, bic_window = 2,
                   inference = FALSE, hierarchy = "strong")
stopifnot(hierarchy_ok(sel$terms, "x"),
          all(c("x", "z", "x:z", "I(x^2)") %in% sel$terms),
          isTRUE(all.equal(sel$BIC, stats::BIC(sel$model))),
          sel$history$dropped[1] == "FULL MODEL",
          nrow(sel$history) == length(setdiff(terms_full, sel$terms)) + 1L)

# A beam of width 1 (greedy search) also returns a valid hierarchical model.
# A wider beam is not guaranteed to reach a lower BIC, so that is not tested.
sel1 <- select_beam(d, "y", forced = "x", candidates = setdiff(terms_full, "x"),
                    rand_terms = "(1|g)", beam_width = 1L, bic_window = 0,
                    inference = FALSE, hierarchy = "strong")
stopifnot(hierarchy_ok(sel1$terms, "x"),
          isTRUE(all.equal(sel1$BIC, stats::BIC(sel1$model))))

# Local effect = analytic derivative of the fitted linear predictor.
m <- sel$model
at <- list(x = 0.8, z = -0.5)
le <- local_effect_ci(m, "x", at)
b <- lme4::fixef(m)
manual <- b[["x"]] + 2 * b[["I(x^2)"]] * at$x + b[["x:z"]] * at$z
h <- 1e-5
nd <- data.frame(x = at$x + c(-h, h), z = at$z, u = 0, g = d$g[1])
numeric_slope <- diff(stats::predict(m, newdata = nd, re.form = NA)) / (2 * h)
stopifnot(isTRUE(all.equal(le$estimate, manual)),
          isTRUE(all.equal(le$estimate, unname(numeric_slope), tolerance = 1e-6)),
          le$se > 0, le$lower < le$estimate, le$upper > le$estimate)

# With no curvature or interaction the local effect is the coefficient itself.
m0 <- lme4::lmer(y ~ x + u + (1 | g), data = d, REML = FALSE)
le0 <- local_effect_ci(m0, "x")
stopifnot(isTRUE(all.equal(le0$estimate, unname(lme4::fixef(m0)[["x"]]))),
          isTRUE(all.equal(le0$se, sqrt(as.matrix(stats::vcov(m0))["x", "x"]))))

# Group comparison in one model: shared curvature and interaction,
# group-specific intercepts and slopes of x and z, and a group-specific x:z
# term (hierarchical: grp:x, grp:z and x:z are all present).
d$grp <- factor(rep(c("A", "B", "C"), length.out = n))
mg <- lme4::lmer(y ~ x + z + I(x^2) + x:z + grp + grp:x + grp:z + grp:x:z + (1 | g),
                 data = d, REML = FALSE)
slope_at <- function(group, x, z) {
  nd <- data.frame(x = x + c(-h, h), z = z, grp = factor(group, levels(d$grp)), g = d$g[1])
  unname(diff(stats::predict(mg, newdata = nd, re.form = NA)) / (2 * h))
}
le_b <- local_effect_ci(mg, "x", list(x = 0.8, z = -0.5, grpB = 1))
le_a <- local_effect_ci(mg, "x", list(x = 0.8, z = -0.5))
dif <- local_effect_diff(mg, "x", list(x = 0.8, z = -0.5, grpB = 1), list(x = 0.8, z = -0.5))
bg <- lme4::fixef(mg)
stopifnot(isTRUE(all.equal(le_b$estimate, slope_at("B", 0.8, -0.5), tolerance = 1e-6)),
          isTRUE(all.equal(le_a$estimate, slope_at("A", 0.8, -0.5), tolerance = 1e-6)),
          isTRUE(all.equal(dif$estimate, le_b$estimate - le_a$estimate)),
          isTRUE(all.equal(dif$estimate, unname(bg[["x:grpB"]] + bg[["x:z:grpB"]] * -0.5))))

# Preserve the previous local estimates, including the 3 x 3 interaction grid.
tab <- TreeArchi:::compute_local_effects_table(m, d)
old <- with(tab, beta_main + ifelse(is.na(partner_var), 0, beta_int * partner_mean) +
              2 * beta_quad * focal_mean)
stopifnot(isTRUE(all.equal(tab$local_beta, old)), all(tab$se > 0),
          all(tab$lower < tab$local_beta), all(tab$upper > tab$local_beta))

# Restore original units even when a metric needs a shift before logging.
raw <- data.frame(y = 1:9, tree_height_m = -2:6, sba_degrees = 11:19)
scaled <- TreeArchi:::prepare_model_data(raw, "y", c("tree_height_m", "sba_degrees"))
for (v in c("tree_height_m", "sba_degrees")) {
  restored <- TreeArchi:::reference_original(scaled[[v]], rep(v, 9), attr(scaled, "transforms"))
  stopifnot(isTRUE(all.equal(restored, raw[[v]])))
}

# Fixed model order matters to beam tie-breaking, including the forced variable.
audit <- tempfile()
variant <- TreeArchi:::run_interaction_quadratic_bic(
  d, "y", "z", "x", "(1|g)", beam_width = 1L, bic_window = 0, out_dir = audit, hierarchy = "strong"
)
stopifnot(all(file.exists(file.path(audit, c("MODEL_FIT_AUDIT.csv", "BEAM_HISTORY.csv",
                                            "NEAR_BEST_MODELS.csv", "SELECTION_CHECK.txt")))),
          identical(attr(terms(variant$full_model), "term.labels"),
                    c("x", "z", "I(x^2)", "I(z^2)", "x:z")),
          hierarchy_ok(variant$selected$terms, "z"))

spec <- TreeArchi:::group_spec
fixed <- c("x", "z", "I(x^2)", "x:z")
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(bad(spec(fixed, "u", character())), bad(spec(fixed, "x", "x:z")),
          bad(spec(fixed, "z", "I(x^2)")), bad(spec(fixed, c("x", "z"), "I(z^2)")),
          bad(spec(c("x", "z"), c("x", "z"), "x:z")),
          identical(spec(fixed, NULL, "z:x")$extra, "x:z"))

# Full integration checks run locally and on the CI matrix.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  # Pooled contrasts are invariant to the per-group reference setting.
  d$id <- seq_len(nrow(d))
  path <- tempfile(fileext = ".csv")
  write.csv(d, path, row.names = FALSE)
  term_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(selected_terms = fixed), term_file, row.names = FALSE)
  compare <- function(within_group) {
    run_treearchi_group_mlr(
      path, tempfile(), "y", "grp", selected_terms = term_file,
      random_effect_var = "g", id_col = "id", group_slopes = c("x", "z"),
      group_extra_terms = c("I(x^2)", "z:x"), lmh_within_group = within_group,
      run_diagnostics = FALSE, make_coef_plot = FALSE, make_group_lineplots = FALSE
    )
  }
  pooled <- compare(FALSE)
  separate <- compare(TRUE)
  delta <- pooled$group_differences
  stopifnot(isTRUE(all.equal(delta, separate$group_differences)),
            !identical(pooled$local_effects$focal_mean, separate$local_effects$focal_mean),
            isTRUE(all.equal(delta$difference, delta$group_effect - delta$mean_effect)),
            max(abs(rowSums(matrix(delta$difference, ncol = 3)))) < 1e-10,
            identical(delta$extrapolation, delta$n_cell < 3L),
            nrow(pooled$group_tests) == 5L, all(is.finite(pooled$group_tests$p.value)),
            all(file.exists(file.path(pooled$out_root, c("01_model/GROUP_TERM_TESTS.csv",
                            "03_group_local_effects/GROUP_DIFFERENCES.csv")))))
  cell <- subset(delta, focal_var == "x" & partner_var == "z" &
                   focal_class == "low" & partner_class == "medium")
  stopifnot(identical(cell$n_cell, as.integer(table(d$grp[dplyr::ntile(d$x, 3) == 1 &
                                                           dplyr::ntile(d$z, 3) == 2]))))
  # Compare a fitted slope and contrast to numerical derivatives and vcov.
  x0 <- cell$focal_mean[1]
  z0 <- cell$partner_mean[1]
  pred <- function(x) {
    new <- data.frame(x = x, z = z0, grp = levels(d$grp), g = d$g[1])
    predict(pooled$model, newdata = new, re.form = NA)
  }
  slopes <- (pred(x0 + h) - pred(x0 - h)) / (2 * h)
  stopifnot(isTRUE(all.equal(cell$group_effect, as.numeric(slopes), tolerance = 1e-6)))
  w <- TreeArchi:::local_effect_weights
  w0 <- w(pooled$model, "x", list(x = x0, z = z0))
  w1 <- w(pooled$model, "x", list(x = x0, z = z0, grpB = 1))
  w2 <- w(pooled$model, "x", list(x = x0, z = z0, grpC = 1))
  contrast <- w1 - (w0 + w1 + w2) / 3
  se <- sqrt(drop(t(contrast) %*% as.matrix(vcov(pooled$model)) %*% contrast))
  stopifnot(isTRUE(all.equal(se, cell$se[2])))

  # A plain lme4 fit exercises group-term likelihood ratios without lmerTest.
  lr <- TreeArchi:::group_term_tests(mg, d, "grp", "y", "(1|g)")
  stopifnot(nrow(lr) == 4L, all(lr$df == 2L), all(is.finite(lr$p.value)),
            all(lr$method == "Likelihood ratio"))

  # Synthetic fan profiles and explicit export of all observed scenarios.
  fan <- subset(pooled$local_effects, effect_type == "interaction")
  fan$target_group <- "B"
  fan$trim_var <- "x"
  fan$trim_tail <- "upper"
  fan$trim_prop <- 0
  fan <- rbind(fan, transform(fan, trim_prop = 0.1, local_beta = local_beta - 0.1))
  p <- plot_treearchi_sensitivity_gradient(fan, "B", c("A", "C"), "x", "upper",
                                            focal_var = "x", partner_var = "z")
  stopifnot(inherits(p, "ggplot"), bad(plot_treearchi_sensitivity_gradient(fan, reference_groups = "A")))
  out <- tempfile()
  idx <- plot_treearchi_sensitivity_gradient(fan, reference_groups = "A", out_dir = out,
                                              width = 12, height = 5)
  stopifnot(nrow(idx) == 2L, all(file.exists(idx$file)),
            file.exists(file.path(out, "GRADIENT_FIGURE_INDEX.csv")))

  # Trimming reuses the specification. Metadata must survive underscores in
  # group names and fractional percentages without parsing directory names.
  d$grp <- paste0("group_", d$grp)
  write.csv(d, path, row.names = FALSE)
  sens <- run_treearchi_sensitivity(
    path, tempfile(), "y", "grp", c("x", "z"), "u",
    selected_terms = fixed, group_slopes = "x", group_extra_terms = "I(x^2)",
    lmh_within_group = FALSE, target_groups = "group_B", trim_tails = "upper",
    trim_props = c(0, .125), random_effect_var = "g", id_col = "id",
    run_diagnostics = FALSE, create_summary_outputs = FALSE
  )
  collected <- collect_treearchi_sensitivity_effects(sens$output_root)
  stopifnot(all(sens$status$fit_ok), all(collected$target_group == "group_B"),
            setequal(collected$trim_prop, c(0, .125)),
            all(c("se", "lower", "upper", "focal_original", "partner_original",
                  "n_cell", "extrapolation") %in% names(collected)),
            all(collected$lower <= collected$local_beta),
            all(collected$local_beta <= collected$upper))
}

# With no hierarchy the interaction remains even when x is removed.
probe <- d
probe$y <- 2 * d$x * d$z + 0.4 * d$z + as.numeric(d$g) / 10 + sin(seq_len(n)) / 8
back <- select_beam(probe, "y", "z", c("x", "u", "x:z", "I(x^2)"), "(1|g)", inference = FALSE)
stopifnot(back$hierarchy == "none", back$beam_width == 1L,
          "z:x" %in% back$terms, !"x" %in% back$terms,
          "x" %in% TreeArchi:::compute_local_effects_table(back$model, probe)$focal_var)
# Compare each accepted step with all its one-term deletions.
active <- c("z", "x", "u", "I(x^2)", "z:x")
for (step in 2:nrow(back$history)) {
  trial <- vapply(setdiff(active, "z"), function(drop) {
    form <- TreeArchi:::make_formula("y", setdiff(active, drop), "(1|g)")
    stats::BIC(TreeArchi:::fit_lmer(form, probe))
  }, numeric(1))
  stopifnot(back$history$dropped[step] == names(which.min(trial)),
            abs(back$history$crit_value[step] - min(trial)) < 1e-6)
  active <- setdiff(active, back$history$dropped[step])
}
