library(TreeArchi)

# Full integration checks run locally and on the CI matrix.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  path <- tempfile(fileext = ".csv")
  writeLines(c("id,height,crown width,span,area,plot", "001,0.25,4,8,1,A",
               "002,0.1,5,NA,0.5,B", "003,0.5,2,4,1,B", "004,1,2,4,1,",
               "005,4,1,2,4,A", "006,10,6,Inf,60,", "007,2,3,6,6,A", "008,NA,7,9,NA,B"),
             path)
  setup <- setup_treearchi_data(path, tempfile(), c("height", "crown width", "span", "area"),
                                log_vars = "height", labels = c(height = "Height (m)"),
                                id_col = "id")
  unlink(path)
  dependencies <- list(area = c("height", "crown width"))
  result <- run_treearchi_trait_selection(setup, derived_from = dependencies)

  # Distributions use each trait's finite values, even outside the PCA sample.
  d <- result$distributions
  h <- d[d$trait == "height", ]
  height <- c(0.25, 0.1, 0.5, 1, 4, 10, 2)
  stopifnot(nrow(d) == 5, all(d$group == "Overall"), all(h$n == 7), all(h$missing == 1),
            isTRUE(all.equal(h$mean[h$scale == "original"], mean(height))),
            isTRUE(all.equal(h$mean[h$scale == "log"], mean(log(height)))),
            d$n[d$trait == "span"] == 6, d$non_finite[d$trait == "span"] == 1)

  # Use the same complete, finite trees before and after the log transformation.
  rows <- c(1, 3, 4, 5, 7)
  original <- setup$data[rows, setup$traits]
  x <- original
  x$height <- log(x$height)
  r <- result$correlations
  stopifnot(identical(result$traits, setup$traits), identical(result$labels, setup$labels),
            result$n_obs == 8, result$n_complete == 5,
            identical(result$ids, setup$ids), identical(unname(which(result$included)), as.integer(rows)),
            isTRUE(all.equal(r$pearson_original, cor(original))),
            isTRUE(all.equal(r$pearson, cor(x))), is.null(r$spearman),
            !("spearman" %in% names(r$pairs)), nrow(r$pairs) == 6, all(r$pairs$n == 5))

  # Direct mathematical dependencies are independent of correlation strength.
  cutoffs <- c(0, 0.6999, 0.7, 0.8999, 0.9, 1)
  classes <- c("Free", "Free", "Judgment", "Judgment", "Avoid", "Avoid")
  stopifnot(identical(TreeArchi:::decision1_compatibility(c(cutoffs, -cutoffs)), rep(classes, 2)),
            identical(r$compatibility, t(r$compatibility)), all(is.na(diag(r$compatibility))),
            identical(r$derived, t(r$derived)), sum(r$derived) == 4,
            r$derived["area", "crown width"], r$compatibility["area", "crown width"] == "Free",
            r$derived["area", "height"], r$compatibility["area", "height"] == "Judgment",
            !r$derived["span", "crown width"], r$compatibility["span", "crown width"] == "Avoid")
  ij <- cbind(r$pairs$trait_1, r$pairs$trait_2)
  stopifnot(all(r$pairs$derived == r$derived[ij]),
            all(r$pairs$compatibility == r$compatibility[ij]),
            all(r$pairs$pearson_original == r$pearson_original[ij]),
            all(r$pairs$pearson_transformed == r$pearson[ij]))

  # A perfectly correlated pair remains in PCA. Its null component has no correlation.
  fit <- prcomp(x, center = TRUE, scale. = TRUE)
  p <- result$pca
  prop <- fit$sdev^2 / sum(fit$sdev^2)
  scores <- as.matrix(p$scores[-1])
  active <- c("PC1", "PC2", "PC3")
  stopifnot(identical(p$scores$id, setup$ids[rows]),
            isTRUE(all.equal(p$variance$proportion, prop)),
            isTRUE(all.equal(p$variance$cumulative, cumsum(prop))),
            isTRUE(all.equal(abs(p$loadings), abs(fit$rotation))),
            all(apply(p$loadings[, active], 2, function(v) v[which.max(abs(v))] > 0)),
            isTRUE(all.equal(unname(scores), unname(scale(x) %*% p$loadings))),
            identical(p$displayed, active[seq_len(which(cumsum(prop) >= .8)[1])]), all(is.na(p$trait_correlations[, "PC4"])),
            isTRUE(all.equal(p$trait_correlations[, active], cor(x, scores[, active]))))
  strongest <- max.col(abs(p$trait_correlations[p$trait_order, p$displayed, drop = FALSE]), ties.method = "first")
  stopifnot(setequal(p$trait_order, result$traits), !is.unsorted(strongest))

  # Height is the response. Span duplicates width. Area uses width.
  cand <- result$candidates
  stopifnot(identical(cand$retained, "crown width"),
            identical(cand$table$status, c("Kept", "Removed", "Removed")),
            identical(result$density_traits, "height"),
            identical(TreeArchi:::pc_pairs(paste0("PC", 1:5), p)[[3]], c("PC4","PC5")))

  # Changing the subset restores rows and preserves both the setup and the previous run.
  pick <- c("crown width", "height")
  restored <- readRDS(file.path(setup$out_dir, "setup.rds"))
  restored$derived_from <- dependencies
  again <- run_treearchi_trait_selection(restored, traits = pick, group_by = "plot",
                                          show_pcs = 1L)
  grouped <- again$distributions
  g <- grouped[grouped$trait == "height" & grouped$scale == "original", ]
  stopifnot(identical(again$traits, pick), identical(again$labels, setup$labels[pick]),
            identical(again$log_vars, "height"), again$n_complete == 7,
            identical(again$pca$scores$id, setup$ids[1:7]),
            identical(rownames(again$pca$loadings), pick),
            identical(again$pca$displayed, "PC1"), ncol(again$pca$trait_correlations) == 2,
            !any(again$correlations$derived), setequal(g$group, c("A", "B", "Missing")),
            g$n[g$group == "Missing"] == 2, g$missing[g$group == "B"] == 1,
            identical(again$derived_from, dependencies),
            identical(restored[names(setup)], setup), result$out_dir != again$out_dir)

  # The earlier entry point still returns Spearman and the same numerical PCA.
  legacy <- run_treearchi_decision1(setup)
  stopifnot(isTRUE(all.equal(legacy$correlations$spearman, cor(x, method = "spearman"))),
            identical(legacy$correlations$pearson, r$pearson), identical(legacy$pca, p),
            all(vapply(legacy$candidates$sets, function(s) "area" %in% s, logical(1))),
            "spearman" %in% names(legacy$plots), legacy$out_dir != result$out_dir)
  files <- c("Decision_1.pdf", "decision1.rds", "distributions.csv", "correlations.csv",
             "pca_traits.csv", "pca_scores.csv")
  for (run in list(result, again, legacy)) {
    snapshot <- readRDS(file.path(run$out_dir, "decision1.rds"))
    stopifnot(dirname(run$out_dir) == setup$out_base,
              setequal(list.files(run$out_dir), files),
              all(file.size(file.path(run$out_dir, files)) > 0),
              identical(snapshot, run[names(run) != "plots"]),
              all(c("distributions", "pearson_original", "correlations", "compatibility",
                    "trait_pc", "scree", "scores", "loadings", "bars", "circles") %in% names(run$plots)))
  }
  ids <- read.csv(file.path(result$out_dir, "pca_scores.csv"), colClasses = "character")$id
  pc <- read.csv(file.path(result$out_dir, "pca_traits.csv"))
  stopifnot(identical(ids, setup$ids[rows]),
            isTRUE(all.equal(pc$correlation, p$trait_correlations[cbind(pc$trait, pc$component)])))

  fails <- function(expr, pattern = ".") {
    msg <- tryCatch({force(expr); ""}, error = conditionMessage)
    if (!grepl(pattern, msg)) stop("Expected ", pattern, ", got ", msg)
  }
  fails(run_treearchi_trait_selection(setup, c("height", "absent")), "absent")
  fails(run_treearchi_trait_selection(setup, c("height", "id")), "id")
  fails(run_treearchi_trait_selection(setup, c("height", "height")))
  fails(run_treearchi_trait_selection(setup, "height"))
  fails(run_treearchi_trait_selection(setup, group_by = "missing_column"))
  fails(run_treearchi_trait_selection(setup, show_pcs = 0))
  fails(run_treearchi_trait_selection(setup, derived_from = list(area = "missing_column")))

  path <- tempfile(fileext = ".csv")
  writeLines(c("a,width,c", "1,5,1", "2,5,2", "3,5,NA", "NA,6,4"), path)
  limited <- setup_treearchi_data(path, tempfile(), c("a", "width", "c"))
  fails(run_treearchi_trait_selection(limited, c("a", "c")))
  fails(run_treearchi_trait_selection(limited, c("a", "width")), "width")

  subpc <- run_treearchi_trait_selection(setup, response = "area",
      density_traits = c("area", "height"), pca_traits = c("height", "crown width"))
  stopifnot(nrow(subpc$pca$loadings) == 2, nrow(subpc$correlations$pearson) == 4,
            length(unique(subpc$plots$distributions$data$panel)) == 4)
  for (type in c("bars", "scores", "circles", "biplot")) {
    view <- plot_treearchi_pca(subpc, type, 1:2, group_by = "plot")
    stopifnot(inherits(view, "ggplot"))
  }
}
