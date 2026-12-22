theme_effect <- function(base_size = 19) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(family = "sans", face = "bold", color = "black"),
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "grey84", linewidth = 0.65),
      plot.title = ggplot2::element_text(face = "bold", size = 27, color = "black"),
      strip.text = ggplot2::element_text(face = "bold", size = 18, color = "black"),
      axis.title = ggplot2::element_text(size = 21, face = "bold", color = "black"),
      axis.text  = ggplot2::element_text(size = 17, face = "bold", color = "black"),
      legend.position = "none"
    )
}

local_effect_panels <- function(effects, transforms, response) {
  key <- paste(effects$focal_var, effects$partner_var)
  profiles <- split(effects, factor(key, levels = unique(key)))
  ncol <- min(4L, ceiling(sqrt(length(profiles))))
  panels <- lapply(profiles, function(d) {
    single <- is.na(d$partner_var[1])
    d$focal_class <- factor(d$focal_class, c("low", "medium", "high"))
    d$level <- factor(if (single) "mean" else d$partner_class, c("low", "medium", "high", "mean"))
    label <- d$focal_var[1]
    if (!single) label <- paste(label, "by", d$partner_var[1])
    ggplot2::ggplot(d, ggplot2::aes(.data$focal_class, .data$local_beta,
                                     colour = .data$level, group = .data$level)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
      ggplot2::geom_line() + ggplot2::geom_point() +
      ggplot2::scale_colour_manual(values = c(low = "#8B3973", medium = "#75569B",
                                              high = "#283F67", mean = "#75569B"),
                                   guide = if (single) "none" else "legend") +
      ggplot2::labs(title = label, x = NULL, y = "Local effect", colour = "Partner") +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold"))
  })
  plot <- patchwork::wrap_plots(unname(panels), ncol = ncol, guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
  list(plot = plot, width = max(6, 4.6 * ncol), height = 1.4 + 3.2 * ceiling(length(panels) / ncol))
}
