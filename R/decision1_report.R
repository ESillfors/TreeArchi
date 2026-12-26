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

selection_text <- c(
  "Select traits. Because the dataset is new and relationships among these traits are not known in advance, trait selection\nfollows a general-to-specific approach [REF: general-to-specific]. Candidate terms are drawn from as broad a set of\nexplanatory traits as possible, so that relationships that might otherwise go unnoticed can be detected. Two restrictions\napply: (1) the model must not contain an exact linear combination of traits; (2) a trait calculated from other traits is\nnot used together with them. For example, DBH/height is not a predictor if DBH or height is a predictor, and crown start\nheight and crown depth are not both used together with tree height. There are no other restrictions; model selection\ndecides which terms are supported.",
  "Correlated traits. Correlation between predictors does not bias the estimates; it increases their standard errors. Only\nexact linear dependence must be removed. Moderately or strongly correlated traits can therefore stay in the candidate set.",
  "Question: Are any candidate traits calculated from other candidate traits (ratios, sums, differences)? If yes, declare them\nwith derived_from = list(...); they are then never combined with their components."
)

decision_header <- function(title, page) {
  grid::grid.newpage()
  decision1_text("TreeArchi", .055, .958, 15, "#243041", TRUE)
  decision1_text(title, .945, .958, 14, "#8B2364", TRUE, "right")
  decision1_box(.055, .933, .89, .001, "#D9DFE9")
  decision1_box(.055, .933, .1, .003, "#9C1F7A")
  decision1_text(page, .945, .04, 10, "#526174", TRUE, "right")
}

report_plot <- function(plot, y, height, width = .91) {
  grid::pushViewport(grid::viewport(.5, y, width, height))
  on.exit(grid::popViewport())
  grob <- if (inherits(plot, "patchwork")) patchwork::patchworkGrob(plot) else ggplot2::ggplotGrob(plot)
  grid::grid.draw(grob)
}

selection_page <- function(d) {
  y <- .898
  for (i in seq_along(selection_text)) {
    lines <- strsplit(selection_text[i], "\n")[[1]]
    for (j in seq_along(lines)) {
      decision1_text(lines[j], .055, y, 12, if (j == 1L) "#64335E" else "#243041", j == 1L)
      y <- y - .018
    }
    y <- y - .012
  }
  h <- min(.043, (y - .125) / (nrow(d) + 1L))
  table <- rbind(c("Trait", "Starting set", "Reason"), as.matrix(d))
  for (i in seq_len(nrow(table))) {
    colour <- if (i == 1L) "#674879" else if (table[i, 2] == "Removed") "#F9E4EF" else "#F3F0F9"
    decision1_box(.055, y - h * .95, .89, h * .94, colour)
    for (j in 1:3) {
      decision1_text(table[i, j], c(.07, .31, .49)[j], y - h * .48, min(11.5, 720 * h),
                     if (i == 1L) "white" else "#343048", i == 1L)
    }
    y <- y - h
  }
}

open_report <- function(file, width, height) {
  # On macOS, Cairo may be compiled in but unusable without XQuartz.
  if (capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = file, width = width, height = height, bg = "white")
  } else if (capabilities("cairo")) {
    grDevices::cairo_pdf(file, width = width, height = height, onefile = TRUE, bg = "white")
  } else grDevices::pdf(file, width = width, height = height, useDingbats = FALSE)
}

write_decision1_report <- function(result) {
  file <- file.path(result$out_dir, "Decision_1.pdf")
  k <- length(result$pca$displayed)
  nr <- max(1, ceiling(k / 3))
  nc <- max(1, ceiling(k / 4))
  height <- max(13, (nr * max(3, .15 * length(result$pca_traits) + .75) + 3.65 * nc) / .78,
                .52 * length(result$traits))
  open_report(file, 16, height)
  on.exit(grDevices::dev.off())
  heading <- "Decision 1: Data overview and trait selection"
  decision_header(heading, "01   /   04")
  decision1_text("Response distribution", .055, .88, 23, "#8B2364", TRUE)
  decision1_text(result$labels[[result$response]], .055, .84, 15)
  report_plot(result$plots$distributions + ggplot2::labs(title = NULL), .46, .65)
  decision_header(heading, "02   /   04")
  report_plot(result$plots$correlations, .50, .81)
  decision_header(heading, "03   /   04")
  decision1_text("Principal components", .055, .897, 19, "#8B2364", TRUE)
  b <- .79 * nr / (nr + nc)
  report_plot(result$plots$bars, .87 - b / 2, b)
  report_plot(result$plots$circles, .08 + (.79 - b) / 2, .79 - b)
  decision_header(heading, "04   /   04")
  selection_page(result$candidates$table)
  more_plots(.078)
  invisible(file)
}

more_plots <- function(y) {
  decision1_text("More plots", .055, y, 11, "#8B2364", TRUE)
  decision1_text("plot_treearchi_distributions()     plot_treearchi_pca()     plot_treearchi_pca3d()",
                 .19, y, 10)
  decision1_text("plot_treearchi_surface3d()     plot_treearchi_surfaces3d()", .19, y - .024, 10)
}
