decision1_panel_columns <- function(panels) {
  # Widen large grids in pairs to accommodate original and logged values.
  2L * ceiling(sqrt(panels) / 4)
}

decision1_plots <- function(result, values) {
  labels <- result$labels
  # The same display label can legitimately describe two different columns.
  repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  labels[repeated] <- paste0(labels[repeated], " [", names(labels)[repeated], "]")
  labels[!nzchar(labels)] <- names(labels)[!nzchar(labels)]

  d <- result$distributions
  headers <- labels[d$trait]
  headers[d$scale == "log"] <- paste0("ln ", headers[d$scale == "log"])
  hist_data <- data.frame(value = unlist(values, use.names = FALSE),
                          panel = rep(seq_len(nrow(d)), d$n), scale = rep(d$scale, d$n))
  distributions <- ggplot2::ggplot(hist_data, ggplot2::aes(x = .data$value, fill = .data$scale)) +
    ggplot2::geom_histogram(bins = 20, colour = "white", linewidth = 0.25) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free",
                        ncol = decision1_panel_columns(nrow(d)),
                        labeller = ggplot2::as_labeller(stats::setNames(headers, seq_along(headers)))) +
    ggplot2::scale_fill_manual(values = c(original = COL$muted, log = COL$low), guide = "none") +
    ggplot2::labs(x = NULL, y = "Observations", title = "Trait distributions",
                  subtitle = "Original values in grey and natural logs in green. Each panel uses its own axes.") +
    theme_modern()

  logs <- result$log_vars
  if (length(logs)) labels[logs] <- paste0("ln ", labels[logs])
  mixed <- result$correlations$pearson
  upper <- upper.tri(mixed)
  mixed[upper] <- result$correlations$spearman[upper]
  correlations <- decision1_matrix_plot(mixed, labels, labels) +
    ggplot2::labs(title = "Trait correlations",
                  subtitle = paste0("Pearson below the diagonal, Spearman above it.  n = ", result$n_complete)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 48, hjust = 1))

  pca <- result$pca
  axes <- sprintf("%s (%.1f%%)", pca$variance$component, 100 * pca$variance$proportion)
  # Null directions have arbitrary loadings and no information about the observations.
  active <- pca$variance$proportion > .Machine$double.eps
  loadings <- decision1_matrix_plot(pca$loadings[, active, drop = FALSE], labels,
                                   sub(" ", "\n", axes[active])) +
    ggplot2::labs(title = "PCA loadings",
                  subtitle = "Signed weights for standardized traits. Percentages show variance explained.")

  scores <- ggplot2::ggplot(pca$scores, ggplot2::aes(x = .data$PC1, y = .data$PC2)) +
    ggplot2::geom_hline(yintercept = 0, colour = COL$zero) +
    ggplot2::geom_vline(xintercept = 0, colour = COL$zero) +
    ggplot2::geom_point(colour = COL$low, alpha = 0.7, size = 2) +
    ggplot2::labs(title = "PCA scores", x = axes[1], y = axes[2],
                  subtitle = paste("One point per complete observation.  n =", result$n_complete)) +
    theme_modern()
  if (!active[2]) {
    scores <- scores + ggplot2::ylim(-1, 1) +
      ggplot2::labs(subtitle = "Only PC1 has variation. Overlapping points can hide observations.")
  }

  list(distributions = distributions, correlations = correlations,
       loadings = loadings, scores = scores)
}

decision1_matrix_plot <- function(m, rows, columns) {
  cells <- data.frame(x = as.vector(col(m)), y = as.vector(row(m)), value = as.vector(m))
  cells$text <- sprintf("%.2f", round(cells$value, 2))
  cells$ink <- ifelse(abs(cells$value) > 0.68, "white", COL$ink)
  ggplot2::ggplot(cells, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$value), colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data$text, colour = .data$ink), size = 3.2) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient2(low = COL$neg, mid = "white", high = COL$pos,
                                  limits = c(-1, 1), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(columns), labels = unname(columns),
                                expand = c(0, 0)) +
    ggplot2::scale_y_reverse(breaks = seq_along(rows), labels = unname(rows),
                             expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_modern() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.background = ggplot2::element_blank())
}
