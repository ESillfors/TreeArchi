#' Explore local effects or predictions as rotatable surfaces
#'
#' Other centred predictors are held at zero. Prediction points restore each
#' tree's own fixed-part residual on the analysis scale before back-transformation.
#' The effect surface uses the same derivative as the local effects table.
#' @param result A [run_treearchi_mlr()] result.
#' @param focal,partner Distinct predictors in the selected model.
#' @param type Show a local derivative or a fixed-part response prediction.
#' @param n Number of grid locations along each axis.
#' @param too_far Mask grid locations beyond this distance from every tree,
#'   using Euclidean distance after dividing by each analysis-scale range.
#' @param out_file Optional HTML path. Without Pandoc the HTML requires its
#'   adjacent dependencies folder.
#' @param out_dir Directory for HTML views of all selected interactions.
#' @return A plotly widget, or invisibly a named list of widgets for the batch.
#' @examples
#' \donttest{
#' if (requireNamespace("plotly", quietly = TRUE) &&
#'     requireNamespace("htmlwidgets", quietly = TRUE)) {
#'   set.seed(21)
#'   d <- data.frame(x = rnorm(80), z = rnorm(80), genus = rep(1:8, 10), tls_id = 1:80)
#'   d$y <- d$x * d$z + d$genus / 10 + rnorm(80, sd = .1)
#'   path <- tempfile(fileext = ".csv")
#'   write.csv(d, path, row.names = FALSE)
#'   fit <- run_treearchi_mlr(path, tempdir(), "y", "x", "z")
#'   p <- plot_treearchi_surface3d(fit, "x", "z")
#'   views <- plot_treearchi_surfaces3d(fit, tempfile(), "prediction")
#' }
#' }
#' @export
plot_treearchi_surface3d <- function(result, focal, partner, type = c("effect", "prediction"),
                                     n = 60, too_far = .10, out_file = NULL) {
  check_widgets()
  type <- match.arg(type)
  vars <- model_predictors(result$model_result$selected$terms)
  if (length(focal) != 1L || length(partner) != 1L || focal == partner ||
      !all(c(focal, partner) %in% vars)) stop("Choose two distinct selected predictors.")
  if (length(n) != 1L || !is.finite(n) || n < 2 || n != floor(n) ||
      length(too_far) != 1L || !is.finite(too_far) || too_far < 0) {
    stop("Use an integer n >= 2 and a non-negative too_far.")
  }
  d <- result$data_used
  tr <- result$transforms
  response <- result$model_info$response_var
  ids <- as.character(d[[result$model_info$id_col]])
  x <- d[[focal]]
  y <- d[[partner]]
  gx <- seq(min(x), max(x), length.out = n)
  gy <- seq(min(y), max(y), length.out = n)
  grid <- expand.grid(x = gx, y = gy)
  nearest <- rep(Inf, nrow(grid))
  for (i in seq_along(x)) {
    distance <- ((grid$x - x[i]) / diff(range(x)))^2 + ((grid$y - y[i]) / diff(range(y)))^2
    nearest <- pmin(nearest, distance)
  }
  scale_back <- function(x, v) reference_original(x, rep(v, length(x)), tr)
  grid$z <- surface_values(result, focal, partner, grid$x, grid$y, type)
  grid$z[nearest > too_far^2] <- NA_real_
  points <- surface_values(result, focal, partner, x, y, type)
  effect <- type == "effect"
  if (!effect) {
    residual <- d[[response]] - stats::predict(result$selected_model, re.form = NA)
    points <- scale_back(points + residual, response)
    grid$z <- scale_back(grid$z, response)
  }
  z <- matrix(grid$z, nrow = n, byrow = TRUE)
  xs <- scale_back(gx, focal)
  ys <- scale_back(gy, partner)
  x <- scale_back(x, focal)
  y <- scale_back(y, partner)
  colours <- if (effect) c("#B5541C", "#E9A36B", "#FFF3A3", "#8FE3B0", "#009688") else
    c("#FFF3A3", "#8FE3B0", "#38C7A3", "#00695C")
  ramp <- Map(function(at, colour) list(at, colour), seq(0, 1, length.out = length(colours)), colours)
  limit <- if (effect) max(abs(z), .Machine$double.eps, na.rm = TRUE)
  p <- plotly::add_surface(plotly::plot_ly(), x = xs, y = ys, z = z, colorscale = ramp,
                           opacity = .92, showscale = effect, connectgaps = FALSE,
                           cmin = if (effect) -limit, cmax = limit, hoverinfo = "skip",
                           colorbar = list(title = list(text = "Effect")))
  if (effect) {
    p <- plotly::add_surface(p, x = range(xs), y = range(ys), z = matrix(0, 2, 2),
                             opacity = .23, showscale = FALSE, hoverinfo = "skip",
                             colorscale = list(list(0, "#5A6570"), list(1, "#5A6570")))
  }
  sets <- if (effect) list(Trees = seq_along(x)) else
    list(Above = which(residual > 0), Below = which(residual <= 0))
  for (key in names(sets)) {
    i <- sets[[key]]
    if (!length(i)) next
    p <- plotly::add_trace(p, type = "scatter3d", mode = "markers", x = x[i], y = y[i],
                           z = points[i], text = ids[i], name = key,
                           marker = list(size = 3.5, color = if (key == "Below") "#B5541C" else "#1B2A30"),
                           hovertemplate = paste0("%{text}<br>", if (effect) "Effect" else "Adjusted response",
                                                  " %{z:.4g}<extra></extra>"))
  }
  logged <- tr$variable[tr$logged]
  scene <- list(xaxis = axis3d(label_term(focal), xs, focal %in% logged),
                yaxis = axis3d(label_term(partner), ys, partner %in% logged),
                zaxis = if (effect) axis3d("Local effect") else
                  axis3d(label_term(response), c(points, grid$z[is.finite(grid$z)]), response %in% logged))
  title <- if (effect) paste("Effect of", label_term(focal), "on", label_term(response)) else
    paste("Predicted", label_term(response))
  save_widget(plotly::layout(p, scene = scene, title = title), out_file)
}

surface_values <- function(result, focal, partner, x, y, type) {
  model <- result$selected_model
  if (type == "effect") {
    # The derivative is affine in these two centred coordinates, so evaluate
    # its intercept and increments once, also for large grids.
    slope <- function(a, b) {
      at <- stats::setNames(list(a, b), c(focal, partner))
      sum(local_effect_weights(model, focal, at) * fixed_coefficients(model))
    }
    zero <- slope(0, 0)
    return(zero + x * (slope(1, 0) - zero) + y * (slope(0, 1) - zero))
  }
  vars <- model_predictors(result$model_result$selected$terms)
  frame <- as.data.frame(matrix(0, length(x), length(vars), dimnames = list(NULL, vars)))
  frame[[focal]] <- x
  frame[[partner]] <- y
  as.numeric(stats::predict(model, newdata = frame, re.form = NA))
}

#' @rdname plot_treearchi_surface3d
#' @export
plot_treearchi_surfaces3d <- function(result, out_dir, type = c("effect", "prediction")) {
  type <- match.arg(type)
  if (missing(out_dir) || is.null(out_dir)) stop("Supply an output directory.")
  terms <- result$model_result$selected$terms
  pairs <- strsplit(terms[grepl(":", terms, fixed = TRUE)], ":", fixed = TRUE)
  if (type == "effect") pairs <- c(pairs, lapply(pairs, rev))
  views <- list()
  for (pair in pairs) {
    name <- paste0(if (type == "effect") "EFFECT3D_" else "PRED3D_", pair[1], "_BY_", pair[2], ".html")
    views[[name]] <- plot_treearchi_surface3d(result, pair[1], pair[2], type,
                                              out_file = file.path(out_dir, name))
  }
  invisible(views)
}
