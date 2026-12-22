library(TreeArchi)
set.seed(531)
d <- data.frame(x = rnorm(100), z = rnorm(100), genus = rep(1:10, 10), plot = rep(1:2, each = 50))
d$y <- d$x * d$z + d$genus / 10 + rnorm(100, sd = .1)
stopifnot(inherits(try(run_treearchi_subsampling(d, "y", "x", "z", .8, reps = 1),
                       silent = TRUE), "try-error"))

# Full integration checks run locally and on the CI matrix.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  s <- run_treearchi_subsampling(d, "y", "x", "z", c(.1, .2), reps = 2, by_group = "plot")
  stopifnot(nrow(s$frequencies) == 10, all(s$frequencies$frequency[s$frequencies$term == "x"] == 1),
            all(is.finite(as.matrix(s$replicates))), length(s$indices) == 4L,
            all(table(d$plot[s$indices[[1]]]) == 45), all(table(d$plot[s$indices[[4]]]) == 40),
            all(vapply(s$indices, anyDuplicated, integer(1)) == 0L))
  i <- s$indices[[1]]
  test <- d[i, ]
  test[c("x","z","y")] <- scale(test[c("x","z","y")], scale = FALSE)
  main <- TreeArchi:::fit_lmer(y ~ z + x + (1 | genus), test)
  stopifnot(abs(BIC(main) - s$replicates$main_effects_bic[1]) < 1e-6)
}
