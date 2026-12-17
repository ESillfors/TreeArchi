# Shared styling for the density panels, correlation matrices and PCA figures.
treearchi_cor_palette <- function() {
  list(neg = "#A899D3", mid = "#F7F4F8", pos = "#C86B98",
       ink = "#243041", muted = "#526174", border = "#D9DFE9",
       compatibility = c(Free = "#EEF2F7", Judgment = "#F3B6DC", Avoid = "#9C1F7A"))
}

treearchi_heatmap_theme <- function(base_size = 13) {
  pal <- treearchi_cor_palette()
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = pal$ink),
      axis.title = ggplot2::element_text(colour = pal$muted),
      plot.title = ggplot2::element_text(face = "bold", colour = pal$ink, size = 18),
      plot.subtitle = ggplot2::element_text(colour = pal$muted, size = 11.5,
                                            margin = ggplot2::margin(t = 3, b = 10)),
      plot.caption = ggplot2::element_text(colour = pal$muted, hjust = 0, size = 10.5,
                                           margin = ggplot2::margin(t = 12)),
      plot.title.position = "plot", plot.caption.position = "plot",
      legend.position = "top", legend.justification = "left",
      legend.text = ggplot2::element_text(colour = pal$ink),
      legend.title = ggplot2::element_text(colour = pal$ink, face = "bold",
                                            margin = ggplot2::margin(r = 14)),
      legend.margin = ggplot2::margin(0, 0, 8, 0),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

decision1_labels <- function(result) {
  labels <- result$labels
  blank <- !nzchar(labels)
  labels[blank] <- names(labels)[blank]
  repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  labels[repeated] <- paste0(labels[repeated], " [", names(labels)[repeated], "]")
  labels
}

decision1_density_plot <- function(result, original, x, groups, labels) {
  # Pair each metric trait with its transformed copy, then show raw-only traits.
  logs <- result$log_vars
  panels <- c(rep(logs, each = 2L), setdiff(result$traits, logs))
  columns <- if (length(panels) >= 8L) 4L else 2L
  logged <- duplicated(panels)
  grouped <- !is.null(result$group_by)
  data <- do.call(rbind, lapply(seq_along(panels), function(i) {
    trait <- panels[i]
    value <- if (logged[i]) x[, trait] else original[, trait]
    ok <- is.finite(value)
    key <- if (grouped) groups[ok] else if (logged[i]) "Natural log" else "Original"
    title <- paste0(if (logged[i]) "ln " else "", labels[[trait]])
    title <- stringr::str_wrap(title, width = if (columns == 4L) 29 else 52)
    data.frame(panel = i, value = value[ok], key = key,
               label = paste0(title, "\nn = ", sum(ok)))
  }))
  headers <- unique(data[c("panel", "label")])
  data$panel <- factor(data$panel, levels = headers$panel, labels = make.unique(headers$label))
  data$median <- ave(data$value, data$panel, data$key, FUN = stats::median)
  data$curve <- ave(data$value, data$panel, data$key, FUN = function(v) length(unique(v))) > 1
  colours <- if (grouped) {
    keys <- unique(groups)
    stats::setNames(grDevices::hcl.colors(length(keys), palette = "Dark 3"), keys)
  } else c(Original = "#7257A0", "Natural log" = "#AC417E")
  data$key <- factor(data$key, levels = names(colours))
  info <- "Explore trait distributions and the effects of transformations."
  if (any(!data$curve)) info <- paste(info, "\nGroups without variation have a median line only.")
  ggplot2::ggplot(data, ggplot2::aes(x = .data$value, colour = .data$key, fill = .data$key)) +
    ggplot2::geom_density(data = function(d) d[d$curve, ], alpha = 0.18,
                          linewidth = 0.85, adjust = 1.05) +
    ggplot2::geom_vline(
      data = function(d) d[!duplicated(d[c("panel", "key")]), ],
      ggplot2::aes(xintercept = .data$median, colour = .data$key),
      linewidth = 0.55, linetype = "dashed", alpha = 0.85, show.legend = FALSE
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free", ncol = columns) +
    ggplot2::scale_colour_manual(values = colours, name = result$group_by) +
    ggplot2::scale_fill_manual(values = colours, name = result$group_by,
                               limits = function(x) intersect(names(colours), x)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.09)),
                                breaks = function(l) pretty(l, n = 3)) +
    ggplot2::labs(x = NULL, y = "Density", title = "Distributions", subtitle = info,
                  caption = "Dashed lines mark medians. Each panel uses all finite values for that trait.") +
    treearchi_heatmap_theme() +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold", colour = "#26344B", hjust = 0, size = 9.5),
      panel.grid.major.y = ggplot2::element_line(colour = "#E7EAF1", linewidth = 0.35),
      panel.spacing = grid::unit(10, "pt"),
      axis.text = ggplot2::element_text(size = 8.5)
    )
}

# Numeric axis keys keep the requested order even for repeated display labels.
decision1_matrix_plot <- function(m, rows, columns, title, subtitle, triangle = FALSE,
                                  classes = NULL, derived = NULL, caption = NULL) {
  pal <- treearchi_cor_palette()
  indices <- if (triangle) which(lower.tri(m), arr.ind = TRUE) else which(!is.na(m), arr.ind = TRUE)
  heat <- data.frame(row = indices[, 1], col = indices[, 2], r = m[indices])
  heat$label <- sprintf("%.2f", round(heat$r, 2) + 0)
  heat$row <- factor(heat$row, levels = rev(seq_along(rows)), labels = rev(unname(rows)))
  heat$col <- factor(heat$col, levels = seq_along(columns), labels = unname(columns))
  if (!is.null(derived) && any(derived)) {
    heat$label <- paste0(heat$label, ifelse(derived[indices], "*", ""))
    caption <- paste0(caption, "\n* Declared mathematical dependency. The colour still shows the statistical result.")
  }
  if (is.null(classes)) {
    heat$fill <- heat$r
    heat$ink <- "#182039"
    scale <- ggplot2::scale_fill_gradient2(
      low = pal$neg, mid = pal$mid, high = pal$pos, midpoint = 0, limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1), name = "Correlation",
      guide = ggplot2::guide_colourbar(barwidth = grid::unit(2.8, "in"),
                                       barheight = grid::unit(0.13, "in"))
    )
  } else {
    heat$fill <- factor(classes[indices], levels = names(pal$compatibility))
    heat$ink <- ifelse(heat$fill == "Avoid", "white", pal$ink)
    scale <- ggplot2::scale_fill_manual(
      values = pal$compatibility, drop = FALSE, name = NULL,
      labels = c("Free   |r| < 0.7", "Judgment   0.7 to < 0.9", "Avoid   |r| >= 0.9"),
      guide = ggplot2::guide_legend(override.aes = list(colour = pal$border, linewidth = 0.4))
    )
  }
  ggplot2::ggplot(heat, ggplot2::aes(x = .data$col, y = .data$row)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$fill), colour = "white", linewidth = 0.65,
                       show.legend = TRUE) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label, colour = .data$ink),
                       size = if (!triangle) 3.8 else if (length(rows) > 16) 3.0 else 3.35) +
    scale + ggplot2::scale_colour_identity() +
    ggplot2::scale_x_discrete(position = if (triangle) "bottom" else "top",
                              expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::labs(x = NULL, y = NULL, title = title, subtitle = subtitle, caption = caption) +
    treearchi_heatmap_theme() +
    ggplot2::theme(axis.text.x = if (triangle)
      ggplot2::element_text(angle = 48, hjust = 1, vjust = 1) else
      ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 6)))
}

decision1_plots <- function(result, original, x, groups) {
  labels <- decision1_labels(result)
  analysis <- labels
  logs <- result$log_vars
  if (length(logs)) analysis[logs] <- paste0("ln ", labels[logs])
  count <- sprintf("Based on %d of %d trees.", result$n_complete, result$n_obs)
  scale <- if (length(logs)) "The prefix ln marks a natural log." else "All traits retained their original scale."
  r <- result$correlations
  pearson <- function(m, labs, title, note) {
    decision1_matrix_plot(m, labs, labs, title, paste(count, note), triangle = TRUE)
  }
  plots <- list(
    distributions = decision1_density_plot(result, original, x, groups, labels),
    pearson_original = pearson(r$pearson_original, labels, "Pearson correlations on the original scale",
                              "Values are in their original units."),
    correlations = decision1_matrix_plot(
      r$pearson, analysis, analysis, "Correlations",
      "Identify overlapping information and mathematical dependencies between traits.",
      triangle = TRUE, derived = r$derived,
      caption = paste("Pearson correlations on the analysis scale.", scale)
    ),
    compatibility = decision1_matrix_plot(
      r$pearson, analysis, analysis, "Trait compatibility",
      paste("Absolute Pearson correlation on the analysis scale.", count),
      triangle = TRUE, classes = r$compatibility, derived = r$derived,
      caption = "Classes use unrounded correlations. Use them as guidance alongside biological knowledge."
    )
  )
  if (!is.null(r$spearman)) {
    plots$spearman <- pearson(r$spearman, labels, "Spearman rank correlations",
                              "Ranks are unchanged by natural logs.")
  }

  pca <- result$pca
  v <- pca$variance
  pct <- 100 * v$proportion
  pcs <- pca$displayed
  ord <- pca$trait_order
  plots$trait_pc <- decision1_matrix_plot(
    pca$trait_correlations[ord, pcs, drop = FALSE], analysis[ord],
    sprintf("%s\n%.1f%%", pcs, pct[seq_along(pcs)]),
    "PCA", "Identify traits representing shared and distinct dimensions of tree architecture.",
    caption = sprintf("Trait-PC correlations. Displayed components explain %.1f%% of the variance. %s",
                      100 * v$cumulative[length(pcs)], scale)
  )
  # Keep the original rotation plot accessible for scripts using the earlier API.
  plots$loadings <- decision1_matrix_plot(
    pca$loadings[, pcs, drop = FALSE], analysis, pcs, "PCA rotation coefficients",
    "These weights define the components from the standardized traits."
  )

  v$percent <- pct
  v$index <- seq_len(nrow(v))
  plots$scree <- ggplot2::ggplot(v, ggplot2::aes(x = .data$index, y = .data$percent)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$component %in% pcs), width = 0.72) +
    ggplot2::scale_fill_manual(values = c("TRUE" = "#9C397B", "FALSE" = "#CFD7E5"), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::scale_x_continuous(breaks = if (nrow(v) <= 24) v$index else ggplot2::waiver()) +
    ggplot2::labs(x = "Principal component", y = "Variance explained (%)",
                  title = "Variance explained by each component",
                  subtitle = sprintf("The highlighted components in the heatmap account for %.1f%% of the total variance.",
                                     sum(pct[v$component %in% pcs]))) +
    treearchi_heatmap_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "#EEF2F7"))

  axes <- sprintf("%s (%.1f%%)", v$component, pct)
  plots$scores <- ggplot2::ggplot(pca$scores, ggplot2::aes(x = .data$PC1, y = .data$PC2)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#CBD5E1") +
    ggplot2::geom_vline(xintercept = 0, colour = "#CBD5E1") +
    ggplot2::geom_point(colour = "#705498", alpha = 0.68, size = 2.4) +
    ggplot2::labs(title = "Individual tree scores", x = axes[1], y = axes[2],
                  subtitle = sprintf("Each point represents one of %d trees. Match scores to tree IDs in pca_scores.csv.",
                                     result$n_complete)) +
    treearchi_heatmap_theme()
  if (is.na(pca$trait_correlations[1, 2])) {
    plots$scores <- plots$scores + ggplot2::ylim(-1, 1) +
      ggplot2::labs(subtitle = "Only PC1 varies. Overlapping points can hide individual trees.")
  }
  plots$candidates <- decision1_candidate_plot(result)
  plots
}

# A single summary for the PDF, the guide and interactive use.
decision1_candidate_plot <- function(result) {
  cand <- result$candidates
  checks <- cand$checks
  d <- cand$evidence
  leading <- c(unlist(cand$groups, use.names = FALSE), cand$retained)
  d <- d[match(union(leading, d$trait), d$trait), ]
  grouped <- !is.na(d$group)
  d$choice <- ifelse(grouped, d$group, "Individual")
  d$label <- decision1_labels(result)[d$trait]
  d$label <- stringr::str_trunc(ifelse(nchar(d$label) > 33, d$trait, d$label), 33)
  calculated <- d$trait %in% names(result$derived_from)
  d$label[calculated] <- paste(d$label[calculated], "*")
  d$sample <- sprintf("%s (%d)", ifelse(d$scale == "log", "log", "raw"), d$n)
  d$axis <- sprintf("%s   %+.2f", d$pc, d$r_pc)
  d$pair <- ifelse(grouped, sprintf("%.2f / %.2f", d$min_abs_r_original, d$min_abs_r), "")
  total <- length(cand$sets)
  d$sets <- "All"
  for (i in seq_len(nrow(d))) {
    ids <- which(vapply(cand$sets, function(s) d$trait[i] %in% s, logical(1)))
    if (length(ids) == total) next
    if (!length(ids)) {
      d$choice[i] <- "Set aside"
      d$sets[i] <- "-"
    } else {
      others <- setdiff(seq_along(cand$sets), ids)
      d$sets[i] <- if (length(ids) <= 3L) paste(ids, collapse = ", ") else
        if (length(others) <= 2L) paste("Except", paste(others, collapse = ", ")) else
          paste(length(ids), "sets")
    }
  }
  d$kind <- ifelse(d$choice == "Set aside", "aside", ifelse(grouped, "group", "individual"))
  d$tone <- c(group = "#8B2364", individual = "#664B97", aside = "#526174")[d$kind]
  d$trait <- factor(d$trait, levels = rev(d$trait))
  subtitle <- if (total == 1L) "One editable starting set." else
    sprintf("%d editable starting sets. Pink groups show alternatives. Lilac rows show individual traits.", total)
  flag <- function(x) {
    if (all(x)) return(if (total == 1L) "Set 1" else "all sets")
    if (!any(x)) return("none")
    if (sum(x) > 5L) return(sprintf("%d of %d sets", sum(x), total))
    paste(if (sum(x) == 1L) "Set" else "Sets", paste(which(x), collapse = ", "))
  }
  note <- if (any(calculated)) "* Calculated traits are set aside when a declared input is included." else
    if (is.null(result$derived_from)) "No calculations declared." else "No calculated traits in this run."
  linear <- checks$linear_original | checks$linear_analysis
  caption <- paste0("Min. |r| compares the weakest group correlation on the original and analysis scales.\n",
                    note, if (any(nzchar(checks$strong_pairs)))
                      paste0("    Review strong pairs in ", flag(nzchar(checks$strong_pairs)), "."),
                    if (any(linear, na.rm = TRUE)) paste0("\nReview linear dependencies in ", flag(linear %in% TRUE), "."),
                    if (anyNA(linear)) "\nToo few trees to check linear dependence in some sets.")
  fills <- c(group = "#F3B6DC", individual = "#D9CCF0", aside = "#E3E6EF")
  pal <- treearchi_cor_palette()
  ggplot2::ggplot(d, ggplot2::aes(y = .data$trait)) +
    ggplot2::geom_tile(ggplot2::aes(x = 50, fill = .data$kind),
                       width = 100, height = .93, alpha = .3) +
    ggplot2::geom_tile(ggplot2::aes(x = 6.7, fill = .data$kind),
                       width = 13.4, height = .93) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::geom_text(ggplot2::aes(label = .data$choice, colour = .data$tone),
                       x = 6.7, fontface = "bold", size = 4) +
    ggplot2::scale_colour_identity() +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), x = 15, hjust = 0, colour = pal$ink, size = 4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$sample), x = 53, colour = pal$muted, size = 3.8) +
    ggplot2::geom_text(ggplot2::aes(label = .data$axis), x = 68, colour = pal$ink, size = 4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$pair), x = 83, colour = pal$ink, size = 3.8) +
    ggplot2::geom_text(ggplot2::aes(label = .data$sets), x = 95, colour = pal$ink, size = 3.8) +
    ggplot2::scale_x_continuous(position = "top", limits = c(0, 100), expand = c(0, 0),
                                breaks = c(6.7, 31, 53, 68, 83, 95),
                                labels = c("Choice", "Trait", "Scale (n)", "Strongest PC", "Min. |r|", "Sets")) +
    ggplot2::labs(title = "Candidate trait sets", subtitle = subtitle, caption = caption,
                  x = NULL, y = NULL) +
    treearchi_heatmap_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(face = "bold"))
}
