# All pages use a single vector graphics device. Nothing is written to the
# working directory, including when a plot is too large for a single page.
decision1_text <- function(text, x, y, size, colour = "#243041", bold = FALSE, align = "left") {
  grid::grid.text(text, x, y, just = c(align, "centre"),
                  gp = grid::gpar(col = colour, fontsize = size, lineheight = 1.18,
                                  fontface = if (bold) "bold" else "plain"))
}

decision1_box <- function(x, y, width, height, colour) {
  grid::grid.rect(x, y, width, height, just = c("left", "bottom"),
                  gp = grid::gpar(fill = colour, col = NA))
}

decision1_overview <- function(result) {
  pal <- treearchi_cor_palette()
  ink <- pal$ink
  muted <- pal$muted
  accent <- "#8B2364"
  pairs <- result$correlations$pairs
  pca <- result$pca
  labels <- decision1_labels(result)
  decision1_text("Trait selection", .055, .882, 33, ink, TRUE)
  decision1_text("Which traits should I include in my analysis?", .055, .832, 17, muted)
  counts <- c(length(labels), length(result$log_vars), result$n_complete, result$n_obs - result$n_complete)
  titles <- c("Traits", "Natural logs", "Complete trees", "Incomplete trees")
  for (i in seq_along(counts)) {
    x <- .055 + (i - 1) * .227
    decision1_text(counts[i], x, .752, 25, accent, TRUE)
    decision1_text(titles[i], x, .716, 11.5, muted)
  }
  decision1_text("Correlations and PCA use the same complete trees. Densities use all finite values per trait.",
                 .055, .672, 11.5, muted)

  # Three small summaries of this run, followed by full figures on later pages.
  headings <- c("Distributions", "Correlations", "PCA")
  notes <- c("Compare the original and\nlog scales for skew and\nunusual observations.",
             "Look for pairs that share\ninformation. Check how the\ntraits were calculated.",
             "Look for traits that vary\ntogether along the same\nprincipal components.")
  accents <- c("#4766AD", "#A13776", "#664B97")
  for (i in 1:3) {
    x <- .055 + (i - 1) * .303
    decision1_box(x, .468, .284, .155, "#F5F6FA")
    decision1_box(x, .62, .284, .003, accents[i])
    decision1_text(headings[i], x + .017, .582, 15, accents[i], TRUE)
    decision1_text(notes[i], x + .017, .518, 11.6, ink)
  }

  decision1_text("Strongest Pearson associations", .055, .416, 16, ink, TRUE)
  decision1_text("Original", .74, .416, 11, muted, TRUE, "right")
  decision1_text("Analysis scale", .935, .416, 11, muted, TRUE, "right")
  idx <- utils::head(order(-abs(pairs$pearson_transformed)), 3)
  for (i in seq_along(idx)) {
    pair <- pairs[idx[i], ]
    y <- .37 - (i - 1) * .046
    decision1_box(.055, y + .022, .89, .001, pal$border)
    name <- paste(labels[pair$trait_1], labels[pair$trait_2], sep = "   /   ")
    decision1_text(stringr::str_trunc(name, 67), .055, y, 11, ink)
    decision1_text(sprintf("%.2f", pair$pearson_original), .74, y, 12, muted, FALSE, "right")
    decision1_text(sprintf("%.2f", pair$pearson_transformed), .935, y, 12, accent, TRUE, "right")
  }
  decision1_text(sprintf("The first two components explain %.1f%% of the variation in these traits.",
                         100 * pca$variance$cumulative[2]), .055, .214, 13, ink, TRUE)
  decision1_box(.055, .095, .005, .077, accent)
  decision1_text("Review the candidate sets at the end of the report. Choose traits using your biological\nquestion, measurement quality and the patterns here. No trait was removed.",
                 .077, .134, 12, ink)
}

decision1_pages <- function(result) {
  plots <- result$plots
  densities <- matrices <- list()
  chunks <- function(items, n) split(items, ceiling(seq_along(items) / n))
  blocks <- function(axis, limit) {
    items <- levels(droplevels(axis))
    count <- ceiling(length(items) / limit)
    chunks(items, ceiling(length(items) / count))
  }
  density <- plots$distributions
  # Rows are original/log pairs. Keep each pair on the same page.
  for (panels in chunks(levels(density$data$panel), 10)) {
    for (keys in chunks(levels(density$data$key), 6)) {
      d <- density$data
      d <- d[d$panel %in% panels & d$key %in% keys, , drop = FALSE]
      if (!nrow(d)) next
      p <- density
      p$data <- d
      densities <- c(densities, list(list(p)))
    }
  }

  # Tile unusually large matrices across pages without changing their order.
  for (name in c("pearson_original", "correlations", "compatibility", "spearman", "trait_pc")) {
    plot <- plots[[name]]
    if (is.null(plot)) next
    d <- plot$data
    for (rows in rev(blocks(d$row, 19))) {
      for (cols in blocks(d$col, if (name == "trait_pc") 10 else 19)) {
        block <- d[d$row %in% rows & d$col %in% cols, , drop = FALSE]
        if (!nrow(block)) next
        p <- plot
        p$data <- block
        if (length(result$traits) <= 6 && name != "trait_pc") {
          p <- p + ggplot2::coord_fixed(ratio = 0.55)
        }
        matrices <- c(matrices, list(p))
      }
    }
  }
  # With just a few traits, stack two short figures instead of stretching
  # a handful of cells to fill an entire page.
  per_page <- if (length(result$traits) <= 6L) 2L else 1L
  candidates <- lapply(chunks(seq_along(result$traits), 24L), function(rows) {
    p <- plots$candidates
    p$data <- p$data[rows, , drop = FALSE]
    list(candidates = p)
  })
  c(densities, chunks(matrices, per_page), list(list(plots$scree, plots$scores)), candidates)
}

write_decision1_report <- function(result) {
  file <- file.path(result$out_dir, "Decision_1.pdf")
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(file, width = 10.8, height = 12.5, onefile = TRUE, bg = "white")
  } else {
    grDevices::pdf(file, width = 10.8, height = 12.5, useDingbats = FALSE)
  }
  on.exit(grDevices::dev.off())
  pages <- decision1_pages(result)
  total <- length(pages) + 1L
  for (i in seq_len(total)) {
    grid::grid.newpage()
    decision1_text("TreeArchi", .055, .958, 14, "#243041", TRUE)
    decision1_text("DECISION 1    /    TRAIT SELECTION", .945, .958, 10, "#8B2364", TRUE, "right")
    decision1_box(.055, .933, .89, .001, "#D9DFE9")
    decision1_box(.055, .933, .1, .003, "#9C1F7A")
    decision1_box(.055, .063, .89, .001, "#D9DFE9")
    decision1_text(sprintf("%d traits     /     %d trees     /     %d complete",
                           length(result$traits), result$n_obs, result$n_complete),
                   .055, .039, 10, "#526174")
    decision1_text(sprintf("%02d   /   %02d", i, total), .945, .039, 10, "#526174", TRUE, "right")
    if (i == 1) {
      decision1_overview(result)
    } else {
      sheet <- pages[[i - 1L]]
      if (length(sheet) == 2L) {
        print(sheet[[1]], vp = grid::viewport(.5, .715, .92, .41))
        print(sheet[[2]], vp = grid::viewport(.5, .287, .92, .41))
      } else if (!is.null(sheet$candidates)) {
        height <- min(.846, .235 + .035 * nrow(sheet[[1]]$data))
        print(sheet[[1]], vp = grid::viewport(.5, .918 - height / 2, .92, height))
      } else {
        print(sheet[[1]], vp = grid::viewport(.5, .5, .92, .846))
      }
    }
  }
  invisible(file)
}
