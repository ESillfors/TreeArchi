validate_plot_traits <- function(traits, available, minimum = 1L) {
  if (!is.character(traits) || length(traits) < minimum || anyDuplicated(traits) ||
      !all(traits %in% available)) stop("Choose at least ", minimum, " distinct traits from the result.")
}

distribution_panels <- function(result, traits) {
  validate_plot_traits(traits, result$traits)
  result$traits <- traits
  decision1_density_plot(result, result$original, result$analysis, result$groups, decision1_labels(result))
}

pc_pairs <- function(pcs, pca) {
  if (length(pcs) == 1L) {
    extra <- setdiff(pca$variance$component, pcs)[1]
    return(list(c(pcs, extra)))
  }
  starts <- seq(1L, length(pcs) - 1L, by = 2L)
  if (length(pcs) %% 2L) starts <- c(starts, length(pcs) - 1L)
  lapply(starts, function(i) pcs[c(i, i + 1L)])
}

pca_bars <- function(pca, pcs) {
  panels <- lapply(pcs, function(pc) {
    v <- pca$variance[pca$variance$component == pc, ]
    r <- pca$trait_correlations[, pc]
    d <- data.frame(trait = factor(names(r), levels = names(sort(r))), r = r)
    ggplot2::ggplot(d, ggplot2::aes(.data$r, .data$trait, fill = .data$r >= 0)) +
      ggplot2::geom_col(width = .72, show.legend = FALSE) +
      ggplot2::geom_vline(xintercept = c(-.7, .7), linetype = 2, colour = "#53416C") +
      ggplot2::scale_fill_manual(values = c("TRUE" = "#C86B98", "FALSE" = "#A899D3")) +
      ggplot2::scale_x_continuous(limits = c(-1, 1), breaks = c(-1, -.7, 0, .7, 1)) +
      ggplot2::labs(x = NULL, y = NULL,
                    title = sprintf("%s: %.1f%% (cumulative %.1f%%)", pc,
                                    100 * v$proportion, 100 * v$cumulative)) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                     plot.title = ggplot2::element_text(size = 11, face = "bold"))
  })
  patchwork::wrap_plots(panels, ncol = if (length(pcs) == 4L) 2L else min(length(pcs), 3L))
}

pca_circles <- function(pca, pcs) {
  pairs <- pc_pairs(pcs, pca)
  panels <- lapply(pairs, function(pair) {
    v <- pca$variance[match(pair, pca$variance$component), ]
    r <- pca$trait_correlations[, pair, drop = FALSE]
    r[!is.finite(r)] <- 0
    d <- data.frame(trait = rownames(r), x = r[, 1], y = r[, 2])
    d$side <- ifelse(d$x < 0, -1, 1)
    # Reserve one distinct row per label in each margin, ordered by endpoint.
    d$label_y <- ave(d$y, d$side, FUN = function(y) {
      if (length(y) == 1L) return(y)
      seq(-.96, .96, length.out = length(y))[rank(y, ties.method = "first")]
    })
    theta <- seq(0, 2 * pi, length.out = 201L)
    circle <- data.frame(x = cos(theta), y = sin(theta))
    ggplot2::ggplot(d) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
      ggplot2::geom_vline(xintercept = 0, colour = "grey80") +
      ggplot2::geom_path(data = circle, ggplot2::aes(.data$x, .data$y), colour = "#A899D3") +
      ggplot2::geom_segment(ggplot2::aes(x = .data$x, y = .data$y, xend = 1.14 * .data$side,
                                         yend = .data$label_y), colour = "#9B93AC", linewidth = .32) +
      ggplot2::geom_segment(ggplot2::aes(xend = .data$x, yend = .data$y), x = 0, y = 0,
                            arrow = grid::arrow(length = grid::unit(1.7, "mm"), type = "closed"),
                            colour = "#593E79", linewidth = .5) +
      ggplot2::geom_text(ggplot2::aes(x = 1.17 * .data$side, y = .data$label_y, label = .data$trait,
                                      hjust = (.data$side < 0) * 1), size = 2.85) +
      ggplot2::coord_fixed(xlim = c(-2.44, 2.44), ylim = c(-1.06, 1.06), expand = FALSE) +
      ggplot2::scale_x_continuous(breaks = c(-1, 0, 1)) +
      ggplot2::labs(x = sprintf("%s (%.1f%%)", pair[1], 100 * v$proportion[1]),
                    y = sprintf("%s (%.1f%%)", pair[2], 100 * v$proportion[2])) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(panel.grid = ggplot2::element_blank())
  })
  patchwork::wrap_plots(panels, ncol = min(2L, length(panels)))
}
