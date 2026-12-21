#' Plot local effects across a trimming gradient
#'
#' Draws interaction profiles from existing sensitivity results. Colours
#' interpolate linearly between observed trimming proportions and the three
#' focal levels. Axis and panel labels use the original target group's
#' reference values. No models are fitted and scenarios are never ranked.
#'
#' @param effects_tbl Data frame from [collect_treearchi_sensitivity_effects()].
#' @param target_group Target group, or NULL for all observed targets.
#' @param reference_groups One or more groups to display at zero trimming.
#' @param trim_var Column used for trimming, or NULL for all.
#' @param trim_tail Either "lower", "upper" or NULL for both tails.
#' @param trim_max Maximum proportion removed, defaulting to the largest
#'   available proportion in each scenario.
#' @param focal_var,partner_var Focal and interacting traits, or NULL for all.
#' @param out_file Optional PNG or SVG path for a single scenario. SVG uses svglite.
#' @param out_dir Directory required if any scenario argument is NULL.
#' @param width,height Output dimensions in inches.
#' @return For a fully specified scenario, a ggplot object. Otherwise, an
#'   invisible data frame indexing every saved figure, also written to
#'   GRADIENT_FIGURE_INDEX.csv.
#' @examples
#' d <- expand.grid(focal_class = c("low", "medium", "high"),
#'                  partner_class = c("low", "medium", "high"),
#'                  trim_prop = c(0, 0.1), group_level = c("A", "B"))
#' d$target_group <- "A"
#' d$trim_var <- d$focal_var <- "tree_height_m"
#' d$trim_tail <- "upper"
#' d$partner_var <- "csh_raw"
#' d$focal_original <- c(12, 18, 24)[as.integer(d$focal_class)]
#' d$partner_original <- c(5, 8, 11)[as.integer(d$partner_class)]
#' d$local_beta <- d$focal_original / 50 - d$trim_prop - 0.1 * (d$group_level == "B")
#' p <- plot_treearchi_sensitivity_gradient(
#'   d, "A", "B", "tree_height_m", "upper",
#'   focal_var = "tree_height_m", partner_var = "csh_raw"
#' )
#' @export
plot_treearchi_sensitivity_gradient <- function(
    effects_tbl, target_group = NULL, reference_groups, trim_var = NULL,
    trim_tail = NULL, trim_max = NULL, focal_var = NULL, partner_var = NULL,
    out_file = NULL, out_dir = NULL, width = 16, height = 7) {
  if (missing(reference_groups) || !length(reference_groups) || anyNA(reference_groups)) {
    stop("Supply at least one reference group.")
  }
  filters <- list(target_group = target_group, trim_var = trim_var, trim_tail = trim_tail,
                  focal_var = focal_var, partner_var = partner_var)
  batch <- any(lengths(filters) == 0L)
  if (batch && is.null(out_dir)) stop("Supply out_dir to save all matching scenarios.")
  if (batch && !is.null(out_file)) stop("Use out_file only for a fully specified scenario.")
  if (!is.null(trim_max) && (length(trim_max) != 1L || !is.finite(trim_max) || trim_max <= 0)) {
    stop("trim_max must be a positive proportion.")
  }
  required <- c(names(filters), "group_level", "focal_class", "partner_class", "trim_prop", "local_beta")
  missing_cols <- setdiff(required, names(effects_tbl))
  if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))
  d <- sensitivity_values(as.data.frame(effects_tbl))
  d <- d[!is.na(d$partner_var) & nzchar(d$partner_var), , drop = FALSE]
  for (key in names(filters)) {
    choice <- filters[[key]]
    if (length(choice) > 1L || anyNA(choice)) stop("Specify one ", key, " or NULL.")
    d[[key]] <- as.character(d[[key]])
    if (!is.null(choice)) d <- d[d[[key]] %in% choice, , drop = FALSE]
  }
  if (!nrow(d)) stop("No matching interaction profiles.")
  d$trim_prop <- as.numeric(as.character(d$trim_prop))
  d$group_level <- as.character(d$group_level)
  scenarios <- unique(d[names(filters)])
  rownames(scenarios) <- NULL
  index <- vector("list", nrow(scenarios))
  for (i in seq_len(nrow(scenarios))) {
    scenario <- scenarios[i, , drop = FALSE]
    data <- dplyr::semi_join(d, scenario, by = names(filters))
    if (!is.null(trim_max)) data <- data[data$trim_prop <= trim_max + 1e-10, , drop = FALSE]
    fig <- gradient_profile(data, scenario, as.character(reference_groups))
    file <- out_file
    if (batch) {
      parts <- vapply(scenario, safe_filename, character(1), max_chars = 20)
      file <- file.path(out_dir, sprintf("%03d_%s.png", i, paste(parts, collapse = "_")))
    }
    if (!is.null(file)) {
      ext <- tolower(sub("^.*\\.", "", file))
      if (!ext %in% c("png", "svg")) stop("Use a .png or .svg file name.")
      if (ext == "svg" && !requireNamespace("svglite", quietly = TRUE)) stop("SVG output requires svglite.")
      device <- if (ext == "svg") svglite::svglite else "png"
      safe_ggsave(file, fig, device = device, width = width, height = height, dpi = 300)
    }
    if (!batch) return(fig)
    index[[i]] <- data.frame(scenario, trim_max = max(data$trim_prop[data$group_level == scenario$target_group]),
                             file = file)
  }
  index <- dplyr::bind_rows(index)
  safe_write_csv(index, file.path(out_dir, "GRADIENT_FIGURE_INDEX.csv"))
  invisible(index)
}

# Interpolate between successive observed curves, retaining every measured
# trim as a boundary even when the sampling intervals are unequal.
gradient_ribbons <- function(target, trims) {
  breaks <- sort(unique(c(trims, seq(0, max(trims), length.out = 101L))))
  xx <- seq(1, 3, length.out = 161L)
  dplyr::bind_rows(lapply(split(target, target$panel), function(part) {
    estimates <- vapply(1:3, function(x) {
      rows <- part$x == x
      stats::approx(part$trim_prop[rows], part$local_beta[rows], xout = breaks)$y
    }, numeric(length(breaks)))
    curves <- apply(estimates, 1, function(y) stats::approx(1:3, y, xout = xx)$y)
    left <- curves[, -ncol(curves)]
    right <- curves[, -1L]
    data.frame(panel = part$panel[1], x = xx,
               removed = rep(100 * (breaks[-1] + breaks[-length(breaks)]) / 2, each = length(xx)),
               ymin = as.vector(pmin(left, right)), ymax = as.vector(pmax(left, right)))
  }))
}

gradient_profile <- function(data, scenario, references) {
  to_index <- function(x) {
    x <- tolower(as.character(x))
    x[x == "mid"] <- "medium"
    match(x, c("low", "medium", "high"))
  }
  data$x <- to_index(data$focal_class)
  data$panel <- to_index(data$partner_class)
  target <- data[data$group_level == scenario$target_group, , drop = FALSE]
  ref <- data[data$group_level %in% references & data$trim_prop == 0, , drop = FALSE]
  trims <- sort(unique(target$trim_prop))
  if (length(trims) < 2L || trims[1] != 0) stop("Each target needs zero and positive trimming levels.")
  if (!all(references %in% ref$group_level)) stop("Missing untrimmed reference group.")
  if (anyNA(target[c("x", "panel", "trim_prop", "local_beta")]) ||
      any(table(target$x, target$panel, target$trim_prop) != 1L) || nrow(target) != 9L * length(trims)) {
    stop("Each trimming level needs one target effect for every low, medium and high combination.")
  }
  base <- target[target$trim_prop == 0, ]
  last <- target[target$trim_prop == max(trims), ]
  labels <- function(index, column, trait_label) {
    text <- c("Low", "Mid", "High")
    if (!column %in% names(base)) return(text)
    values <- base[[column]][match(1:3, index)]
    unit <- if (grepl("[(].+[)]$", trait_label)) sub(".*[(](.+)[)]$", " \\1", trait_label) else ""
    ifelse(is.finite(values), paste0(text, "\n(", signif(values, 3), unit, ")"), text)
  }
  focal <- unname(short_pretty(label_term(scenario$focal_var)))
  partner <- unname(short_pretty(label_term(scenario$partner_var)))
  panel_labels <- paste(sub(" [(].+[)]$", "", partner),
                        sub("\n", " ", labels(base$panel, "partner_original", partner)), sep = "\n")
  ribbons <- gradient_ribbons(target, trims)
  ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "black", linetype = "dashed") +
    (if (all(c("lower", "upper") %in% names(base)))
      ggplot2::geom_ribbon(data = base, ggplot2::aes(x = .data$x, ymin = .data$lower,
                                                    ymax = .data$upper), fill = "#FFD23F", alpha = .20)) +
    ggplot2::geom_ribbon(data = ribbons,
      ggplot2::aes(x = .data$x, ymin = .data$ymin, ymax = .data$ymax,
                   fill = .data$removed, group = .data$removed), colour = NA) +
    ggplot2::geom_line(data = ref, ggplot2::aes(.data$x, .data$local_beta, group = .data$group_level),
                       colour = "#514F58", linewidth = .9) +
    ggplot2::geom_line(data = base, ggplot2::aes(.data$x, .data$local_beta),
                       colour = "#FFD23F", linewidth = 1.65) +
    ggplot2::geom_line(data = last, ggplot2::aes(.data$x, .data$local_beta),
                       colour = "#008C7A", linewidth = 1.25) +
    ggplot2::facet_wrap(~panel, nrow = 1,
      labeller = ggplot2::as_labeller(stats::setNames(panel_labels, 1:3))) +
    ggplot2::scale_x_continuous(breaks = 1:3, labels = labels(base$x, "focal_original", focal),
                                expand = ggplot2::expansion(mult = .14)) +
    ggplot2::scale_fill_gradientn(colours = c("#FFF3A3", "#D9F7C8", "#8FE3B0", "#38C7A3", "#009688"),
                                  values = c(0, .28, .52, .76, 1), limits = c(0, 100 * max(trims)),
                                  name = "Removed (%)") +
    ggplot2::labs(title = paste("Group", scenario$target_group, "/", scenario$trim_tail,
                                 "tail of", short_pretty(label_term(scenario$trim_var))),
                  subtitle = sprintf("Yellow shows the original target. Teal shows %.1f%% removed. Grey shows untrimmed groups %s.",
                                     100 * max(trims), paste(references, collapse = ", ")),
                  x = focal, y = "Local marginal effect") +
    ggplot2::theme_minimal(base_size = 16) +
    ggplot2::theme(text = ggplot2::element_text(colour = "black"),
                   axis.text = ggplot2::element_text(colour = "black", size = 16),
                   strip.text = ggplot2::element_text(colour = "black", face = "bold", size = 16),
                   legend.text = ggplot2::element_text(colour = "black", size = 16),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.spacing = grid::unit(1.5, "lines"),
                   plot.title = ggplot2::element_text(face = "bold"))
}
