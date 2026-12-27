# Resolve the transformation once, even when fitting many subsamples.
model_log_vars <- function(vars, log_vars) {
  if (is.null(log_vars)) log_vars <- intersect(vars, metric_vars_allow)
  if (!is.character(log_vars) || anyNA(log_vars) || !all(log_vars %in% vars)) {
    stop("Use NULL or a character vector of model variables for log_vars.")
  }
  show_vars <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"
  message("Logged: ", show_vars(intersect(vars, log_vars)),
          "\nNot logged: ", show_vars(setdiff(vars, log_vars)))
  unique(log_vars)
}

# Retain the exact shifts and centres used for back-transforming reference values.
prepare_model_data <- function(df, response, predictors, center_response = TRUE,
                               log_vars = NULL) {
  vars <- unique(c(response, predictors))
  if (is.null(log_vars)) log_vars <- metric_vars_allow
  dat <- df[, vars, drop = FALSE]
  info <- data.frame(variable = vars, logged = vars %in% log_vars,
                     shift = 0, centre = 0)
  for (i in seq_along(vars)) {
    v <- vars[i]
    x <- dat[[v]]
    if (is.character(x)) x <- suppressWarnings(as.numeric(x))
    if (!is.numeric(x) || !length(x) || any(!is.finite(x))) {
      stop("Expected finite numeric data for ", v, " after complete-case filtering.")
    }
    if (info$logged[i]) {
      if (min(x) <= 0) info$shift[i] <- abs(min(x)) + 1e-6
      x <- log(x + info$shift[i])
    }
    if (center_response || v != response) {
      x <- scale(x, center = TRUE, scale = FALSE)
      info$centre[i] <- attr(x, "scaled:center")
    }
    dat[[v]] <- as.numeric(x)
  }
  attr(dat, "transforms") <- info
  dat
}

reference_original <- function(values, variables, info) {
  if (is.null(info)) return(values)
  i <- match(variables, info$variable)
  original <- values + info$centre[i]
  logged <- which(info$logged[i])
  original[logged] <- exp(original[logged]) - info$shift[i[logged]]
  original
}
