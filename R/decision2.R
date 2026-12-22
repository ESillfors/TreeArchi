#' Record the choice of size controls
#'
#' Write a one-page Decision 2 PDF in a separate directory under the setup
#' output base. This records the intended comparison before fitting a model.
#' @param setup A [setup_treearchi_data()] result.
#' @param forced The one overall size variable retained in all models.
#' @param candidates Other size dimensions to offer for model selection.
#' @return Invisibly, the PDF path.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("tree_vol_m3,tree_height_m", "2,20", "3,24", "5,32"), path)
#' setup <- setup_treearchi_data(path, tempdir(), c("tree_vol_m3", "tree_height_m"))
#' run_treearchi_decision2(setup, "tree_vol_m3", "tree_height_m")
#' @export
run_treearchi_decision2 <- function(setup, forced, candidates = character()) {
  if (!is.character(forced) || length(forced) != 1L || !is.character(candidates) ||
      !all(c(forced, candidates) %in% setup$traits) || anyDuplicated(c(forced, candidates))) {
    stop("Choose one forced trait and distinct size candidates from setup$traits.")
  }
  file <- file.path(new_run_directory(setup$out_base, "02_decision2"), "Decision_2.pdf")
  open_report(file, 12, 8)
  on.exit(grDevices::dev.off())
  decision_header("Decision 2: Which dimensions of size are accounted for?", "01   /   01")
  decision1_box(.055, .555, .89, .30, "#F3F0F9")
  decision1_text("What this shows", .085, .797, 17, "#674879", TRUE)
  decision1_text(paste("Forced in every model  / ", forced), .085, .723, 14, bold = TRUE)
  others <- if (length(candidates)) paste(candidates, collapse = ", ") else "None"
  decision1_text(stringr::str_wrap(paste("Size candidates  / ", others), 86), .085, .635, 13)
  decision1_box(.055, .225, .89, .27, "#FBEAF3")
  decision1_text("What to do", .085, .435, 17, "#8B2364", TRUE)
  decision1_text("Force one overall size variable. Keep height and crown size as candidates", .085, .361, 14)
  decision1_text("when relevant. They are controlled only if retained in the selected model.", .085, .306, 14)
  more_plots(.13)
  invisible(file)
}
