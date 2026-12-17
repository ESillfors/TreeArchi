library(TreeArchi)

# Exercise the numerical screen without opening a graphics device.
screen <- function(original, x = original, pcs = 1L) {
  traits <- colnames(x)
  links <- TreeArchi:::decision1_dependencies(NULL, traits, traits)
  result <- list(traits = traits, included = rep(TRUE, nrow(x)),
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
s <- screen(x)
stopifnot(identical(s, screen(x, pcs = ncol(x))),
          identical(unname(s$groups), list(c("a", "b"), c("d", "e"))),
          identical(s$retained, c("c", "f", "g")),
          identical(unname(s$sets), list(c("a", "c", "d", "f", "g"),
                                         c("b", "c", "d", "f", "g"),
                                         c("a", "c", "e", "f", "g"))),
          identical(s$checks$strong_pairs, c("a / c", "", "a / c")),
          all(s$checks$n_traits == 5L), !any(s$checks$linear_analysis))

# A strong pair alone cannot create a group. Symmetric directions leave
# the first two axes orthogonal, with a different peak for each trait.
theta <- c(35, 55, -35, -55, 0) * pi / 180
rotated <- u[, 1:2] %*% rbind(cos(theta), sin(theta))
colnames(rotated) <- letters[1:5]
distinct <- screen(rotated)
stopifnot(cor(rotated)[1, 2] > .9, !length(distinct$groups),
          identical(distinct$retained, colnames(rotated)))

# An exact sum can be invisible to pairwise screening. Each scale needs
# its own rank check. With no groups the full trait set is preserved.
angle <- 2 * pi * seq_len(12) / 12
a <- 5 + sin(angle)
b <- 5 + cos(angle)
z <- cbind(a = a, b = b, total = a + b)
raw <- screen(z, log(z))
logged <- screen(exp(z), z)
stopifnot(!length(raw$groups), identical(raw$sets[[1]], colnames(z)),
          raw$checks$linear_original, !raw$checks$linear_analysis,
          !logged$checks$linear_original, logged$checks$linear_analysis,
          is.na(screen(z[c(1, 5, 9), ])$checks$linear_original))

# Every possible representative is available even for a single group.
one <- screen(cbind(a = a, twice = 2 * a, opposite = -a))
stopifnot(!length(one$retained), length(one$sets) == 3L,
          all(lengths(one$sets) == 1L), !any(one$checks$linear_original))
