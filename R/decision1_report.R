# The report uses a single vector graphics device, including for large matrices.
decision1_text <- function(text, x, y, size, colour = "#243041", bold = FALSE, align = "left") {
  grid::grid.text(text, x, y, just = c(align, "centre"),
                  gp = grid::gpar(col = colour, fontsize = size, lineheight = 1.18,
                                  fontface = if (bold) "bold" else "plain"))
}

decision1_box <- function(x, y, width, height, colour) {
  grid::grid.rect(x, y, width, height, just = c("left", "bottom"),
                  gp = grid::gpar(fill = colour, col = NA))
}

decision1_code <- function(code, y) {
  decision1_box(.055, y - .021, .89, .042, "#FBF3F8")
  decision1_box(.055, y - .021, .004, .042, "#9C1F7A")
  grid::grid.text(code, .075, y, just = "left",
                  gp = grid::gpar(fontfamily = "mono", fontsize = 11.5, col = "#533555"))
}

decision1_pages <- function(result) {
  plots <- result$plots
  chunks <- function(items, n) split(items, ceiling(seq_along(items) / n))
  blocks <- function(axis, limit) {
    items <- levels(droplevels(axis))
    count <- ceiling(length(items) / limit)
    chunks(items, ceiling(length(items) / count))
  }
  pages <- list()
  add <- function(section, plot, data) {
    plot$data <- data
    pages[[length(pages) + 1L]] <<- list(section = section, plot = plot)
  }

  # Tile unusually large matrices without changing either axis order.
  for (name in c("trait_pc", "correlations", "compatibility")) {
    p <- plots[[name]]
    d <- p$data
    for (rows in rev(blocks(d$row, 19))) {
      for (cols in blocks(d$col, if (name == "trait_pc") 10 else 19)) {
        block <- d[d$row %in% rows & d$col %in% cols, , drop = FALSE]
        if (nrow(block)) add(name, p, block)
      }
    }
  }

  # Keep original/log pairs adjacent, including at a page break.
  density <- plots$distributions
  for (panels in chunks(levels(density$data$panel), 28L)) {
    for (keys in chunks(levels(density$data$key), 6L)) {
      d <- density$data
      d <- d[d$panel %in% panels & d$key %in% keys, , drop = FALSE]
      if (nrow(d)) add("distributions", density, d)
    }
  }
  for (rows in chunks(seq_along(result$traits), 19L)) {
    add("candidates", plots$candidates, plots$candidates$data[rows, , drop = FALSE])
  }
  pages
}

decision1_selection_page <- function(plot, sets) {
  decision1_text("Select representative traits", .055, .89, 19, bold = TRUE)
  steps <- c("Choose one biologically relevant representative from each group of redundant traits.",
             "Retain all other relevant traits providing distinct information.",
             "Avoid combinations of mathematically dependent traits.",
             "Explore alternative trait sets by substituting representative traits.")
  for (i in seq_along(steps)) {
    y <- .876 - .024 * i
    decision1_box(.056, y - .003, .007, .006, "#9C397B")
    decision1_text(steps[i], .076, y, 11.8)
  }
  h <- min(.574, .21 + .023 * nrow(plot$data))
  print(plot, vp = grid::viewport(.5, .76 - h / 2, .92, h))
  decision1_text(paste("The objective is to retain complementary architectural information",
                       "for subsequent general-to-specific modelling."),
                 .055, .73 - h, 11, "#664B97", TRUE)
  if (length(sets) > 1L && length(sets[[2]]) >= 2L) {
    decision1_code("d1_alternative <- run_treearchi_trait_selection(setup, traits = d1$candidates$sets[[2]])",
                   .68 - h)
  }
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
  # For small matrices the two correlation views fit on a single page.
  if (length(result$traits) <= 6L) {
    pages[[2]]$below <- pages[[3]]$plot
    pages <- pages[-3L]
  }
  total <- length(pages)
  for (i in seq_along(pages)) {
    grid::grid.newpage()
    decision1_text("TreeArchi", .055, .958, 14, "#243041", TRUE)
    decision1_text("Decision 1: Trait selection", .945, .958, 12, "#8B2364", TRUE, "right")
    decision1_box(.055, .933, .89, .001, "#D9DFE9")
    decision1_box(.055, .933, .1, .003, "#9C1F7A")
    decision1_box(.055, .063, .89, .001, "#D9DFE9")
    decision1_text(sprintf("%d traits     /     %d trees     /     %d complete",
                           length(result$traits), result$n_obs, result$n_complete),
                   .055, .039, 10, "#526174")
    decision1_text(sprintf("%02d   /   %02d", i, total), .945, .039, 10, "#526174", TRUE, "right")
    page <- pages[[i]]
    if (i == 1L) {
      decision1_text("Which traits should I include in my analysis?", .055, .891, 20, "#8B2364", TRUE)
      decision1_text("Start with a broad set of architectural traits.", .055, .85, 13)
      decision1_code("d1 <- run_treearchi_trait_selection(setup)", .804)
      print(page$plot, vp = grid::viewport(.5, .42, .92, .68))
    } else if (!is.null(page$below)) {
      print(page$plot, vp = grid::viewport(.5, .715, .92, .41))
      print(page$below, vp = grid::viewport(.5, .287, .92, .41))
    } else if (page$section == "candidates") {
      decision1_selection_page(page$plot, result$candidates$sets)
    } else {
      print(page$plot, vp = grid::viewport(.5, .5, .92, .846))
    }
  }
  invisible(file)
}
