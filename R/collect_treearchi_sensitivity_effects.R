#' Collect TreeArchi sensitivity local effects
#'
#' @param sensitivity_dir Sensitivity output directory.
#' @param out_file Optional output CSV path.
#'
#' @return Data frame of collected local effects including se, lower, upper,
#'   focal_original and partner_original from the group fits.
#' @export
collect_treearchi_sensitivity_effects <- function(
    sensitivity_dir,
    out_file = NULL
) {

  if (!dir.exists(sensitivity_dir)) {
    stop("sensitivity_dir does not exist.", call. = FALSE)
  }

  effect_files <- list.files(
    sensitivity_dir,
    pattern = "LOCAL_EFFECTS.*\\.csv$|ALL_LOCAL_EFFECTS.*\\.csv$|ALL_ANALYTIC_MARGINAL_EFFECTS.*\\.csv$|ALL_GROUP_LOCAL_EFFECTS.*\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )

  effect_files <- effect_files[
    !grepl("ALL_SENSITIVITY_LOCAL_EFFECTS", basename(effect_files))
  ]

  read_one <- function(path) {

    x <- tryCatch(
      utils::read.csv(path, stringsAsFactors = FALSE, colClasses = c(group_level = "character")),
      error = function(e) NULL
    )

    if (is.null(x)) return(NULL)

    needed <- c("focal_var", "local_beta")

    if (!all(needed %in% names(x))) {
      return(NULL)
    }

    x <- sensitivity_values(x)
    x$source_file <- path
    # New runs record exact proportions and group identifiers, including
    # names that cannot be reconstructed from a sanitised directory name.
    meta <- file.path(dirname(dirname(dirname(path))), "SCENARIO.csv")
    if (file.exists(meta)) {
      scenario <- utils::read.csv(meta, colClasses = c(target_group = "character"))
      for (key in names(scenario)) x[[key]] <- scenario[[key]]
      return(x)
    }

    path_parts <- strsplit(
      normalizePath(path, winslash = "/", mustWork = FALSE),
      "/"
    )[[1]]

    tg_dirs <- path_parts[
      grepl("^TG.+_[lu][0-9]+$", path_parts)
    ]

    if (length(tg_dirs) >= 1) {

      base_path <- tg_dirs[1]

      parts <- strsplit(base_path, "_")[[1]]

      target_group_value <- sub("^TG", "", parts[1])

      trim_tail_prop <- parts[length(parts)]

      trim_tail_code <- substr(trim_tail_prop, 1, 1)

      trim_tail_value <- ifelse(
        trim_tail_code == "l",
        "lower",
        "upper"
      )

      trim_prop_value <- as.numeric(
        sub("^[lu]", "", trim_tail_prop)
      ) / 100

      if (length(parts) > 2) {
        trim_var_value <- paste(
          parts[2:(length(parts) - 1)],
          collapse = "_"
        )
      } else {
        trim_var_value <- NA_character_
      }

    } else {

      target_group_value <- NA_character_
      trim_var_value <- NA_character_
      trim_tail_value <- NA_character_
      trim_prop_value <- NA_real_
    }

    x$target_group <- target_group_value
    x$trim_var <- trim_var_value
    x$trim_tail <- trim_tail_value
    x$trim_prop <- trim_prop_value

    x
  }

  lst <- lapply(effect_files, read_one)

  lst <- lst[
    !vapply(lst, is.null, logical(1))
  ]

  if (length(lst) == 0) {
    stop(
      "No usable local effect CSV files found.",
      call. = FALSE
    )
  }

  all_names <- unique(
    unlist(
      lapply(lst, names)
    )
  )

  align_cols <- function(x) {

    missing <- setdiff(
      all_names,
      names(x)
    )

    for (m in missing) {
      x[[m]] <- NA
    }

    x[, all_names, drop = FALSE]
  }

  out <- do.call(
    rbind,
    lapply(lst, align_cols)
  )

  if (is.null(out_file)) {
    out_file <- file.path(
      sensitivity_dir,
      "ALL_SENSITIVITY_LOCAL_EFFECTS.csv"
    )
  }

  utils::write.csv(
    out,
    out_file,
    row.names = FALSE
  )

  message(
    "Collected local effects: ",
    nrow(out)
  )

  message(
    "Saved to: ",
    out_file
  )

  out
}

clean_text <- function(x) {
  x <- as.character(x)
  x <- tolower(x)
  x <- gsub("^log_", "", x)
  x <- gsub("_", " ", x)
  x <- gsub("\\.", " ", x)
  x <- gsub("\\([^\\)]*\\)", "", x)
  x <- gsub("\\[[^\\]]*\\]", "", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

is_forbidden_trim_var <- function(x, exclude_trim_vars) {
  x_clean <- clean_text(x)
  x_raw <- as.character(x)

  x_raw %in% exclude_trim_vars |
    grepl("projected", x_clean) |
    grepl("^cd raw$|^cd$|crown diameter", x_clean)
}

sensitivity_values <- function(x) {
  fields <- c("local_beta", "se", "lower", "upper", "focal_original", "partner_original")
  for (field in intersect(fields, names(x))) x[[field]] <- as.numeric(as.character(x[[field]]))
  x
}

save_case_effects <- function(dat, cases, out_dir, name) {
  keys <- c("target_group", "trim_var", "trim_tail", "focal_var", "partner_var")
  if ("trim_prop" %in% names(cases)) keys <- c(keys, "trim_prop")
  cells <- dplyr::semi_join(dat, cases, by = keys)
  safe_write_csv(cells, file.path(out_dir, paste0(name, "_CASE_EFFECTS.csv")))
}
