# Find overlap before proposing any representatives. A shared axis alone
# is insufficient, and a chain of strong pairs need not form a group.
decision1_candidates <- function(result, original, x) {
  traits <- result$traits
  pc <- result$pca$trait_correlations
  strength <- abs(pc)
  strength[is.na(strength)] <- 0
  peak <- max.col(strength, ties.method = "first")
  r_pc <- pc[cbind(seq_along(traits), peak)]
  min_pc <- 0.7
  min_pair <- decision1_thresholds[["Avoid"]]
  axis <- ifelse(abs(r_pc) >= min_pc, peak, 0L)
  same_axis <- outer(axis, axis, "==") & outer(axis > 0L, axis > 0L, "&")
  r <- result$correlations$pearson
  support <- r * outer(sign(r_pc), sign(r_pc))
  support[!same_axis] <- 0
  tree <- stats::hclust(stats::as.dist(1 - support), method = "complete")
  cluster <- stats::cutree(tree, h = 1 - min_pair)
  groups <- split(traits, factor(cluster, levels = unique(cluster)))
  groups <- groups[lengths(groups) > 1L]
  names(groups) <- sprintf("Group %d", seq_along(groups))
  retained <- setdiff(traits, unlist(groups, use.names = FALSE))

  # Input order gives a reproducible example, without ranking the biology.
  first <- vapply(groups, function(g) g[1], character(1))
  sets <- list(traits[traits %in% c(retained, first)])
  weakest <- function(m) min(abs(m[upper.tri(m)]))
  evidence <- data.frame(trait = traits, group = NA_character_, pc = colnames(pc)[peak],
                         r_pc = r_pc, min_abs_r_original = NA_real_, min_abs_r = NA_real_,
                         n = unname(colSums(is.finite(original))),
                         scale = ifelse(traits %in% result$log_vars, "log", "original"))
  for (name in names(groups)) {
    g <- groups[[name]]
    rows <- traits %in% g
    evidence$group[rows] <- name
    evidence$min_abs_r_original[rows] <- weakest(result$correlations$pearson_original[g, g])
    evidence$min_abs_r[rows] <- weakest(r[g, g])
    for (alternative in g[-1]) {
      chosen <- c(setdiff(sets[[1]], g[1]), alternative)
      sets[[length(sets) + 1L]] <- traits[traits %in% chosen]
    }
  }
  names(sets) <- sprintf("Set %d", seq_along(sets))
  checks <- decision1_candidate_checks(sets, result, original, x)
  list(groups = groups, retained = retained, sets = sets, checks = checks,
       evidence = evidence, min_pc = min_pc, min_pair = min_pair)
}

# Calculated traits may depend on their inputs even at low correlation.
# Numerical rank also detects undeclared linear combinations on either scale.
decision1_candidate_checks <- function(sets, result, original, x) {
  pairs <- result$correlations$pairs
  raw <- scale(original[result$included, , drop = FALSE])
  analysis <- scale(x[result$included, , drop = FALSE])
  dependent <- function(z, traits) {
    if (length(traits) >= nrow(z)) return(NA)
    qr(z[, traits, drop = FALSE], tol = 1e-10)$rank < length(traits)
  }
  do.call(rbind, lapply(names(sets), function(name) {
    s <- sets[[name]]
    included <- pairs$trait_1 %in% s & pairs$trait_2 %in% s
    links <- pairs$dependency[included & pairs$derived]
    strong <- pairs[included & pairs$compatibility == "Avoid", ]
    data.frame(set = name, n_traits = length(s),
               dependencies = if (is.null(result$derived_from)) NA_character_ else
                 paste(links, collapse = ", "),
               linear_original = dependent(raw, s), linear_analysis = dependent(analysis, s),
               strong_pairs = paste(paste(strong$trait_1, strong$trait_2, sep = " / "),
                                    collapse = ", "))
  }))
}
