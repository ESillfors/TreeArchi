amazon_traits <- c(
  "sba_degrees", "ba2", "bar", "cdhr", "rvr", "dhr", "sbr", "sbl", "sbd",
  "clvr_m.2", "branch_len", "csh_raw", "ch_raw", "cd_raw", "projected_area_m2",
  "alpha_volume_m3", "dbh_m", "tree_height_m", "tree_vol_m3", "AGB_TLS"
)

read_setup_csv <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (!length(lines)) stop("Missing CSV header.")
  lines[1] <- sub("^\ufeff", "", lines[1])
  header <- gsub('"[^"]*"', "", lines[1])
  sep <- if (grepl(";", header, fixed = TRUE)) ";" else ","
  con <- textConnection(lines)
  on.exit(close(con))
  widths <- utils::count.fields(con, sep = sep, quote = '"', comment.char = "",
                                blank.lines.skip = FALSE)
  # Continuation lines inside quoted records have NA counts.
  if (length(widths) && is.na(widths[length(widths)])) stop("Unclosed quoted CSV field.")
  widths <- widths[!is.na(widths)]
  if (!length(widths) || !widths[1]) stop("Missing CSV header.")
  # A blank line in a single-column file represents one empty value.
  if (widths[1] == 1L) widths[widths == 0L] <- 1L
  bad <- which(widths != widths[1])
  if (length(bad)) {
    i <- bad[1]
    stop("Data record ", i - 1L, " has ", widths[i],
         " fields, expected ", widths[1], " from the header.")
  }
  data <- utils::read.csv(text = lines, sep = sep, colClasses = "character",
                          na.strings = character(), check.names = FALSE,
                          row.names = NULL, fill = FALSE, blank.lines.skip = FALSE)
  if (anyDuplicated(names(data)) || any(!nzchar(names(data)))) {
    stop("Column names must be unique and non-empty.")
  }
  list(data = data, sep = sep)
}

setup_missing <- function(x) {
  is.na(x) | trimws(x) %in% c("", "NA", "N/A", "NaN", "NULL", "na", "n/a")
}

numeric_trait <- function(x, trait) {
  x <- trimws(x)
  x[setup_missing(x)] <- NA_character_
  valid <- grepl("^[+-]?(([0-9]+[.,]?[0-9]*|[.,][0-9]+)([eE][+-]?[0-9]+)?|Inf(inity)?)$", x)
  bad <- which(!is.na(x) & !valid)
  if (length(bad)) {
    stop("Invalid numeric value for ", trait, " at record ", bad[1], ": ", x[bad[1]])
  }
  as.numeric(chartr(",", ".", x))
}

setup_options <- function(columns, traits, preset, log_vars = NULL, labels = NULL,
                          default_log = missing(log_vars), default_labels = missing(labels)) {
  if (!is.null(preset) && !identical(preset, "amazonface")) stop("Unknown preset.")
  available <- intersect(amazon_traits, columns)
  if (is.null(traits) && !is.null(preset)) {
    absent <- setdiff(amazon_traits, columns)
    if (length(absent)) warning("Missing preset columns: ", paste(absent, collapse = ", "))
    traits <- available
  }
  if (!is.character(traits) || !length(traits) || anyDuplicated(traits)) {
    stop("Select at least one trait and use unique names.")
  }
  absent <- setdiff(traits, columns)
  if (length(absent)) stop("Missing trait columns: ", paste(absent, collapse = ", "))
  selected <- if (!is.null(preset)) intersect(traits, available) else character()
  if (default_log) log_vars <- setdiff(selected, shape_vars)
  log_vars <- log_vars %||% character()
  if (!is.character(log_vars) || !all(log_vars %in% traits)) {
    stop("log_vars must contain selected traits only.")
  }
  resolved <- stats::setNames(traits, traits)
  if (default_labels || !is.null(labels)) resolved[selected] <- pretty_names[selected]
  if (!default_labels && length(labels)) {
    if (!is.character(labels) || is.null(names(labels)) || anyDuplicated(names(labels)) ||
        anyNA(labels) || !all(names(labels) %in% traits)) {
      stop("Supply labels as a named character vector for selected traits.")
    }
    resolved[names(labels)] <- labels
  }
  list(traits = traits, log_vars = unique(log_vars), labels = resolved)
}

setup_command <- function(x) {
  args <- x[c("data_path", "out_base", "traits", "log_vars", "labels", "id_col", "preset")]
  values <- vapply(args, function(a) paste(deparse(a, backtick = TRUE), collapse = "\n"),
                   character(1))
  c("setup <- TreeArchi::setup_treearchi_data(",
    paste0("  ", names(args), " = ", values, c(rep(",", length(args) - 1), "")), ")")
}

new_run_directory <- function(out_base, stage) {
  prefix <- file.path(out_base, paste0(stage, format(Sys.time(), "_%Y%m%d_%H%M%S")))
  folder <- prefix
  i <- 0L
  while (!dir.create(folder, showWarnings = FALSE)) {
    if (!file.exists(folder)) stop("Cannot create output directory: ", folder)
    i <- i + 1L
    folder <- paste0(prefix, "_", i)
  }
  folder
}

#' Prepare and validate tree trait data
#'
#' Reads a UTF-8 comma or semicolon CSV. A single decimal point or comma
#' represents a decimal separator. Thousands separators are unsupported.
#' Empty fields, NA, N/A, NaN, NULL, na and n/a denote missing trait values.
#' Log settings require positive finite observed values and leave data unchanged.
#' Writes setup.R, setup.rds, trait_summary.csv and DATA_CHECK.txt in a new
#' timestamped subdirectory. Existing models use their own transformation rules.
#' @param data_path Path to the CSV file.
#' @param out_base Parent directory for setup output.
#' @param traits Unique column names. Defaults to available preset traits.
#' @param log_vars Selected traits to log later. Defaults to the preset settings
#'   or none. Explicit NULL disables all log settings.
#' @param labels Named character vector overriding individual labels. Explicit
#'   NULL restores original names for every trait.
#' @param id_col Optional unique, non-missing identifier column.
#' @param preset NULL for manual selection or "amazonface" for catalogue defaults.
#' @return A list with original-scale data, traits, log_vars, labels, ids,
#'   id_col, preset, paths, separator, trait_summary and observation counts.
#' @examples
#' path <- tempfile(fileext = ".csv")
#' writeLines(c("tls_id,dbh_m", "001,0.42"), path)
#' setup <- setup_treearchi_data(path, tempdir(), "dbh_m", id_col = "tls_id")
#' setup$trait_summary
#' @export
setup_treearchi_data <- function(data_path, out_base, traits = NULL, log_vars = NULL,
                                 labels = NULL, id_col = NULL, preset = NULL) {
  data_path <- normalizePath(data_path, winslash = "/", mustWork = TRUE)
  input <- read_setup_csv(data_path)
  data <- input$data
  opt <- setup_options(names(data), traits, preset, log_vars, labels,
                       missing(log_vars), missing(labels))
  ids <- seq_len(nrow(data))
  if (!is.null(id_col)) {
    if (!is.character(id_col) || length(id_col) != 1 || !id_col %in% names(data)) {
      stop("Unknown ID column: ", id_col)
    }
    ids <- data[[id_col]]
    if (any(setup_missing(ids))) stop("Missing identifiers in ", id_col)
    if (anyDuplicated(ids)) stop("Duplicated identifier in ", id_col, ": ", ids[anyDuplicated(ids)])
  }
  for (v in opt$traits) data[[v]] <- numeric_trait(data[[v]], v)
  summary <- do.call(rbind, lapply(opt$traits, function(v) {
    x <- data[[v]]
    observed <- x[!is.na(x)]
    data.frame(trait = v, label = unname(opt$labels[v]), log = v %in% opt$log_vars,
               missing = sum(is.na(x)), non_finite = sum(!is.finite(observed)),
               constant = length(unique(observed)) == 1L,
               min = if (length(observed)) min(observed) else NA_real_,
               median = stats::median(observed),
               max = if (length(observed)) max(observed) else NA_real_)
  }))
  bad <- summary$log & (summary$non_finite > 0 |
                        (!is.na(summary$min) & summary$min <= 0))
  if (any(bad)) {
    stop("Log traits must be finite and strictly positive: ",
         paste(sprintf("%s (min = %s)", summary$trait[bad], summary$min[bad]), collapse = ", "))
  }
  if (!dir.exists(out_base)) dir.create(out_base, recursive = TRUE)
  out_base <- normalizePath(out_base, winslash = "/", mustWork = TRUE)
  folder <- new_run_directory(out_base, "00_data_setup")
  result <- c(opt, list(data = data, ids = ids, id_col = id_col, preset = preset,
                        data_path = data_path, out_base = out_base, out_dir = folder,
                        separator = input$sep, trait_summary = summary,
                        n_obs = nrow(data), n_traits = nrow(summary),
                        n_complete = sum(stats::complete.cases(data[opt$traits]))))
  report <- c(paste("Field separator:", input$sep), paste("Observations:", result$n_obs),
              paste("Selected traits:", result$n_traits),
              paste("Complete observations:", result$n_complete),
              utils::capture.output(print(summary, row.names = FALSE)))
  writeLines(enc2utf8(report), file.path(folder, "DATA_CHECK.txt"), useBytes = TRUE)
  writeLines(enc2utf8(setup_command(result)), file.path(folder, "setup.R"), useBytes = TRUE)
  utils::write.csv(summary, file.path(folder, "trait_summary.csv"), row.names = FALSE,
                   fileEncoding = "UTF-8")
  saveRDS(result, file.path(folder, "setup.rds"))
  result
}
