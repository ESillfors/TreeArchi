#' Draw original and log distributions or PCA views
#'
#' Return a plot without writing any files unless a path is supplied.
#' @param result A [run_treearchi_trait_selection()] result.
#' @param traits Trait names. Distributions default to all traits. The 3D view
#'   needs exactly three distinct traits.
#' @param type Sorted bars, correlation circles, score biplot or tree scores.
#' @param pcs Component numbers or names. Default to the cumulative target
#'   (80 percent by default). A lone component is paired with another for 2D views.
#' @param pca_traits Optional subset on which to refit PCA using the same trees.
#' @param group_by Grouping column from setup for scores or biplots.
#' @param out_file Optional figure path. Use HTML for a rotatable plot.
#' @return A ggplot or patchwork for static views, or a plotly widget for 3D.
#' @examples
#' \donttest{
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("a,b,c", "1,3,7", "4,2,6", "5,2,3", "7,8,2"), path)
#' setup <- setup_treearchi_data(path, tempdir(), c("a", "b", "c"))
#' d1 <- run_treearchi_trait_selection(setup)
#' p <- plot_treearchi_distributions(d1, "a")
#' scores <- plot_treearchi_pca(d1, "scores", 1:2)
#' if (requireNamespace("plotly", quietly = TRUE) &&
#'     requireNamespace("htmlwidgets", quietly = TRUE)) {
#'   view <- plot_treearchi_pca3d(d1, c("a", "b", "c"))
#' }
#' }
#' @export
plot_treearchi_distributions <- function(result, traits = NULL, out_file = NULL) {
  traits <- traits %||% result$traits
  p <- distribution_panels(result, traits)
  if (!is.null(out_file)) safe_ggsave(out_file, p, 13, max(5, 3 * ceiling(length(traits) / 2)))
  p
}

#' @rdname plot_treearchi_distributions
#' @export
plot_treearchi_pca <- function(result, type = c("bars", "circles", "biplot", "scores"),
                                pcs = NULL, pca_traits = NULL, group_by = NULL, out_file = NULL) {
  type <- match.arg(type)
  pca <- result$pca
  if (!is.null(pca_traits)) {
    validate_plot_traits(pca_traits, result$traits, 2L)
    pca <- decision1_pca(result$analysis[result$included, pca_traits, drop = FALSE],
                         result$ids[result$included], cumulative = result$pca_cumulative)
  }
  available <- pca$variance$component
  if (is.numeric(pcs)) {
    if (anyNA(pcs) || !all(pcs %in% seq_along(available))) stop("Invalid component number.")
    pcs <- available[pcs]
  }
  pcs <- pcs %||% pca$displayed
  validate_plot_traits(pcs, available[pca$variance$proportion > .Machine$double.eps])
  p <- switch(type, bars = pca_bars(pca, pcs), circles = pca_circles(pca, pcs),
              pca_scores_plot(result, pca, pcs, group_by, type == "biplot"))
  if (!is.null(out_file)) {
    n <- if (type == "bars") ceiling(length(pcs) / 3) else ceiling(length(pcs) / 4)
    safe_ggsave(out_file, p, 16, 5 * n, limitsize = FALSE)
  }
  p
}

pca_scores_plot <- function(result, pca, pcs, group_by, biplot) {
  group <- if (is.null(group_by)) rep("All trees", result$n_complete) else {
    data <- cbind(result$group_data, as.data.frame(result$original))
    decision1_groups(data, group_by)[result$included]
  }
  panels <- lapply(pc_pairs(pcs, pca), function(pair) {
    d <- data.frame(x = pca$scores[[pair[1]]], y = pca$scores[[pair[2]]], group = group)
    v <- pca$variance[match(pair, pca$variance$component), ]
    axes <- sprintf("%s (%.1f%%)", pair, 100 * v$proportion)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$group), alpha = .7,
                          show.legend = !is.null(group_by)) +
      ggplot2::labs(x = axes[1], y = axes[2], colour = group_by) + treearchi_heatmap_theme()
    if (!biplot) return(p)
    r <- pca$trait_correlations[, pair, drop = FALSE] * .8 * max(abs(c(d$x, d$y)))
    r[!is.finite(r)] <- 0
    arrows <- data.frame(x = r[, 1], y = r[, 2], trait = rownames(r))
    p + ggplot2::geom_segment(data = arrows, ggplot2::aes(xend = .data$x, yend = .data$y),
                              x = 0, y = 0, arrow = grid::arrow(length = grid::unit(2, "mm"))) +
      ggrepel::geom_text_repel(data = arrows, ggplot2::aes(label = .data$trait), seed = 1)
  })
  patchwork::wrap_plots(panels, ncol = min(length(panels), 2L), guides = "collect")
}

check_widgets <- function() {
  if (!requireNamespace("plotly", quietly = TRUE) || !requireNamespace("htmlwidgets", quietly = TRUE)) {
    stop("Install plotly and htmlwidgets to use rotatable figures.")
  }
}

save_widget <- function(p, out_file) {
  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    out_file <- file.path(normalizePath(dirname(out_file)), basename(out_file))
    single <- requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()
    htmlwidgets::saveWidget(p, out_file, selfcontained = single)
  }
  p
}

axis3d <- function(title, values = NULL, logged = FALSE) {
  axis <- list(title = list(text = title, font = list(size = 16)), tickfont = list(size = 13))
  if (logged && all(values > 0)) {
    k <- floor(log10(min(values))):ceiling(log10(max(values)))
    ticks <- as.vector(outer(c(1, 2, 5), 10^k))
    ticks <- ticks[ticks >= min(values) & ticks <= max(values)]
    if (length(ticks) < 3L) ticks <- pretty(values, 5)
    axis$type <- "log"
    axis$tickvals <- ticks[ticks > 0 & ticks >= min(values) & ticks <= max(values)]
  }
  axis
}

#' @rdname plot_treearchi_distributions
#' @export
plot_treearchi_pca3d <- function(result, traits, out_file = NULL) {
  check_widgets()
  validate_plot_traits(traits, result$traits, 3L)
  if (length(traits) != 3L) stop("Choose exactly three traits.")
  x <- result$analysis[result$included, traits, drop = FALSE]
  fit <- stats::prcomp(x, center = TRUE, scale. = TRUE)
  p <- plotly::plot_ly(x = x[, 1], y = x[, 2], z = x[, 3], text = result$ids[result$included],
                       type = "scatter3d", mode = "markers", name = "Trees",
                       marker = list(size = 3, color = "#7B5B99"), hoverinfo = "text")
  for (i in 1:3) {
    v <- fit$rotation[, i] * fit$scale * 2
    ends <- rbind(fit$center - v, fit$center + v)
    colour <- c("#AB3869", "#3A7492", "#4A305F")[i]
    p <- plotly::add_trace(p, x = ends[, 1], y = ends[, 2], z = ends[, 3],
                           type = "scatter3d", mode = "lines", name = paste0("PC", i),
                           line = list(color = colour, width = 6), inherit = FALSE)
    p <- plotly::add_trace(p, type = "cone", x = ends[2, 1], y = ends[2, 2], z = ends[2, 3],
                           u = v[1], v = v[2], w = v[3], showscale = FALSE, sizeref = .18,
                           colorscale = list(list(0, colour), list(1, colour)), inherit = FALSE)
  }
  labels <- paste0(ifelse(traits %in% result$log_vars, "ln ", ""), result$labels[traits])
  scene <- stats::setNames(lapply(labels, axis3d), c("xaxis", "yaxis", "zaxis"))
  save_widget(plotly::layout(p, scene = scene), out_file)
}
