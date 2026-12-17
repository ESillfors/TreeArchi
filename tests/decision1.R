library(TreeArchi)

path <- tempfile(fileext = ".csv")
writeLines(c("id,height,crown width,span", "001,0.25,4,8", "002,0.1,5,NA",
             "003,0.5,2,4", "004,1,2,4", "005,4,1,2", "006,10,6,Inf",
             "007,2,3,6", "008,NA,7,9"), path)
setup <- setup_treearchi_data(path, tempfile(), c("height", "crown width", "span"),
                               log_vars = "height", labels = c(height = "Height (m)"),
                               id_col = "id")
unlink(path)
result <- run_treearchi_decision1(setup)

# Distributions use each trait's finite values, even outside the PCA sample.
d <- result$distributions
h <- d[d$trait == "height", ]
height <- c(0.25, 0.1, 0.5, 1, 4, 10, 2)
stopifnot(nrow(d) == 4, all(h$n == 7), all(h$missing == 1),
          isTRUE(all.equal(h$mean[h$scale == "original"], mean(height))),
          isTRUE(all.equal(h$mean[h$scale == "log"], mean(log(height)))),
          d$n[d$trait == "span"] == 6, d$non_finite[d$trait == "span"] == 1)

# Perfectly correlated traits stay in both matrices and the PCA.
rows <- c(1, 3, 4, 5, 7)
x <- setup$data[rows, setup$traits]
x$height <- log(x$height)
stopifnot(identical(result$traits, setup$traits), identical(result$labels, setup$labels),
          result$n_obs == 8, result$n_complete == 5,
          isTRUE(all.equal(result$correlations$pearson, cor(x))),
          isTRUE(all.equal(result$correlations$spearman, cor(x, method = "spearman"))))
fit <- prcomp(x, center = TRUE, scale. = TRUE)
p <- result$pca
prop <- fit$sdev^2 / sum(fit$sdev^2)
stopifnot(identical(p$scores$id, setup$ids[rows]),
          isTRUE(all.equal(p$variance$proportion, prop)),
          isTRUE(all.equal(p$variance$cumulative, cumsum(prop))),
          isTRUE(all.equal(abs(p$loadings), abs(fit$rotation))),
          isTRUE(all.equal(unname(as.matrix(p$scores[-1])), unname(scale(x) %*% p$loadings))))

# Changing the subset restores rows and preserves both the setup and the previous run.
pick <- c("crown width", "height")
restored <- readRDS(file.path(setup$out_dir, "setup.rds"))
again <- run_treearchi_decision1(restored, traits = pick)
stopifnot(identical(again$traits, pick), identical(again$labels, setup$labels[pick]),
          identical(again$log_vars, "height"), again$n_complete == 7,
          identical(again$pca$scores$id, setup$ids[1:7]),
          identical(rownames(again$pca$loadings), pick),
          identical(restored, setup),
          result$out_dir != again$out_dir)
files <- c("distributions.csv", "pearson.csv", "spearman.csv", "pca_variance.csv",
           "pca_loadings.csv", "pca_scores.csv", "distributions.png", "correlations.png",
           "loadings.png", "scores.png")
for (run in list(result, again)) {
  snapshot <- readRDS(file.path(run$out_dir, "decision1.rds"))
  stopifnot(dirname(run$out_dir) == setup$out_base,
            all(file.size(file.path(run$out_dir, files)) > 0),
            identical(snapshot, run[names(run) != "plots"]),
            length(run$plots) == 4, all(vapply(run$plots, inherits, logical(1), "ggplot")))
}

fails <- function(expr, pattern = ".") {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  if (!grepl(pattern, msg)) stop("Expected ", pattern, ", got ", msg)
}
fails(run_treearchi_decision1(setup, c("height", "absent")), "absent")
fails(run_treearchi_decision1(setup, c("height", "id")), "id")
fails(run_treearchi_decision1(setup, c("height", "height")))
fails(run_treearchi_decision1(setup, "height"))

path <- tempfile(fileext = ".csv")
writeLines(c("a,width,c", "1,5,1", "2,5,2", "3,5,NA", "NA,6,4"), path)
limited <- setup_treearchi_data(path, tempfile(), c("a", "width", "c"))
fails(run_treearchi_decision1(limited, c("a", "c")))
fails(run_treearchi_decision1(limited, c("a", "width")), "width")
