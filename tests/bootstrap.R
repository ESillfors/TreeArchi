library(TreeArchi)

set.seed(102)
d <- data.frame(size = rnorm(96), width = rnorm(96), genus = rep(1:12, each = 8))
d$y <- d$size + .2 * d$width + d$genus / 5 + rnorm(96, sd = .3)
fit <- function(model) list(selected_model = model, data_used = d)
check <- function(x, b) {
  stopifnot(all(x$lower_99 <= x$lower_95), all(x$lower_95 <= x$upper_95),
            all(x$upper_95 <= x$upper_99), all(x$fits == b),
            all(x$same_sign >= 0 & x$same_sign <= 1))
}

plain <- fit(lm(y ~ size + width + size:width, d))
folder <- tempfile()
b <- run_treearchi_bootstrap(plain, reps = 60, seed = 42, out_dir = folder)
check(b, 60)
stopifnot(identical(b$term, names(coef(plain$selected_model))[-1]),
          identical(b$estimate, unname(coef(plain$selected_model)[-1])),
          isTRUE(all.equal(b, read.csv(file.path(folder, "BOOTSTRAP_ESTIMATES.csv")))))
# The same independently reproduced draws must give both pairs of endpoints.
set.seed(42)
samples <- replicate(60, {
  i <- sample.int(nrow(d), replace = TRUE)
  coef(lm(y ~ size + width + size:width, d[i, ]))[-1]
})
expected <- t(apply(samples, 1, quantile, c(.025, .975, .005, .995)))
stopifnot(isTRUE(all.equal(unname(as.matrix(b[3:6])), unname(expected))),
          isTRUE(all.equal(b$same_sign, unname(rowMeans(sign(samples) == sign(b$estimate))))))
only_size <- fit(lm(y ~ size, d))
one <- run_treearchi_bootstrap(only_size, reps = 25)
check(one, 25)
stopifnot(identical(one$term, "size"))
other <- run_treearchi_bootstrap(only_size, reps = 25, level = .90)
stopifnot(identical(names(other), c("term", "estimate", "lower_90", "upper_90", "same_sign", "fits")),
          other$lower_90 >= one$lower_95, other$upper_90 <= one$upper_95)

mixed <- fit(TreeArchi:::fit_lmer(y ~ size + width + (1 | genus), d))
m <- run_treearchi_bootstrap(mixed, reps = 15)
check(m, 15)
stopifnot(identical(m$term, c("size", "width")),
          identical(m$estimate, unname(lme4::fixef(mixed$selected_model)[-1])))
