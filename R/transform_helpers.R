# Retain the exact shifts and centres used for back-transforming reference values.
prepare_model_data <- function(df, response, predictors, center_response = TRUE) {
  vars <- unique(c(response, predictors))
  dat <- df[, vars, drop = FALSE]
  info <- data.frame(variable = vars, logged = vars %in% metric_vars_allow,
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
