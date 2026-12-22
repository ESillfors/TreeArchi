library(TreeArchi)

# Exercise the numerical screen without opening a graphics device.
screen <- function(original, x = original, pcs = 1L, derived_from = NULL) {
  traits <- colnames(x)
  links <- TreeArchi:::decision1_dependencies(derived_from, traits, traits)
  result <- list(traits = traits, included = rep(TRUE, nrow(x)),
                 derived_from = derived_from,
                 correlations = TreeArchi:::decision1_correlations(original, x, FALSE, links),
                 pca = TreeArchi:::decision1_pca(x, seq_len(nrow(x)), pcs))
  TreeArchi:::decision1_candidates(result, original, x)
}

# Orthogonal columns give known correlations. Both a-b and a-c are strong,
# but b-c is weaker. The d-e pair is negative. f is only moderately related
# to d. g varies independently of both dominant axes.
u <- scale(contr.helmert(12))
mix <- function(i, j, r) r * u[, i] + sqrt(1 - r^2) * u[, j]
x <- cbind(a = u[, 1], b = mix(1, 2, .97), c = mix(1, 7, .92),
           d = u[, 3], e = mix(3, 4, -.94), f = mix(3, 5, .75), g = u[, 6])
# High and moderate correlations alone never remove predictors.
stopifnot(identical(screen(x)$retained, colnames(x)),
          identical(screen(x, pcs = ncol(x))$retained, colnames(x)),
          identical(screen(x, derived_from = list(b = c("a","c")))$retained,
                    setdiff(colnames(x), "b")))
# Rank checks apply on both scales, even without a declaration.
summed <- cbind(x, h = x[, "a"] + x[, "c"])
full <- cbind(x, h = u[, 8])
stopifnot(identical(screen(summed, full)$retained, colnames(x)),
          identical(screen(full, summed)$retained, colnames(x)))
display <- function(x) TreeArchi:::decision1_pca(x, seq_len(nrow(x)))$displayed
stopifnot(identical(display(u[, 1:5]), paste0("PC", 1:4)),
          identical(display(u[, 1:9]), paste0("PC", 1:8)),
          identical(display(u[, 1:10]), paste0("PC", 1:8)),
          identical(display(u), paste0("PC", 1:9)),
          identical(display(cbind(u, u)), paste0("PC", 1:9)))
