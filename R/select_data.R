#' Select tree traits interactively
#'
#' Choose a CSV, optional preset, traits, log settings, labels, ID and output
#' folder. The equivalent call to [setup_treearchi_data()] is printed.
#' Requires an interactive session. Cancel file or trait selection or leave
#' the output directory blank to exit.
#' @return The setup list invisibly, or NULL on cancellation.
#' @examples
#' if (interactive()) setup <- select_treearchi_data()
#' @export
select_treearchi_data <- function() {
  if (!interactive()) stop("Data selection requires an interactive R session.")
  path <- tryCatch(file.choose(), error = function(e) NULL)
  if (!length(path) || !nzchar(path)) return(invisible(NULL))
  columns <- names(read_setup_csv(path)$data)
  yes <- function(prompt) tolower(trimws(readline(prompt))) %in% c("y", "yes")
  preset <- if (yes("Use AmazonFACE defaults? [y/N] ")) "amazonface"
  initial <- if (!is.null(preset)) intersect(amazon_traits, columns)
  traits <- utils::select.list(columns, preselect = initial, multiple = TRUE,
                               title = "Choose trait columns")
  if (!length(traits)) return(invisible(NULL))
  opt <- setup_options(columns, traits, preset)
  logs <- utils::select.list(traits, preselect = opt$log_vars, multiple = TRUE,
                             title = "Choose log traits (empty for none)")
  labels <- opt$labels
  if (yes("Edit labels? [y/N] ")) {
    for (v in traits) {
      label <- readline(paste0(v, " [", labels[v], "]: "))
      if (nzchar(label)) labels[v] <- label
    }
  }
  id <- utils::select.list(columns, title = "Choose ID (cancel for row numbers)")
  out <- trimws(readline("Output directory (blank to cancel): "))
  if (!nzchar(out)) return(invisible(NULL))
  result <- setup_treearchi_data(path, out, traits, logs, labels,
                                 if (nzchar(id)) id, preset)
  cat(setup_command(result), sep = "\n")
  invisible(result)
}
