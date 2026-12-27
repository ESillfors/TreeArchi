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
  logged <- transforms$variable[transforms$logged]
  panels <- lapply(profiles, function(d) {
    single <- is.na(d$partner_var[1])
    d$focal_class <- factor(d$focal_class, c("low", "medium", "high"))
    d$level <- factor(if (single) "mean" else d$partner_class, c("low", "medium", "high", "mean"))
    label <- d$focal_var[1]
    if (!single) label <- paste(label, "by", d$partner_var[1])
    ylab <- if (response %in% logged && d$focal_var[1] %in% logged) {
      "Local elasticity (unitless)"
    } else if (response %in% logged) {
      "Change in ln(response) per unit of focal"
    } else if (d$focal_var[1] %in% logged) {
      "Change in response per unit of ln(focal)"
    } else "Change in response per unit of focal"
    dodge <- ggplot2::position_dodge(width = .36)
    ggplot2::ggplot(d, ggplot2::aes(.data$focal_class, .data$local_beta,
                                     colour = .data$level, group = .data$level)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
      ggplot2::geom_line(position = dodge) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                             width = .12, position = dodge) +
      ggplot2::geom_point(ggplot2::aes(shape = .data$extrapolation, alpha = .data$extrapolation),
                          size = 2.3, position = dodge) +
      ggplot2::scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 1), guide = "none") +
      ggplot2::scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = .45), guide = "none") +
      ggplot2::scale_colour_manual(values = c(low = "#8B3973", medium = "#75569B",
                                              high = "#283F67", mean = "#75569B"),
                                   guide = if (single) "none" else "legend") +
      ggplot2::labs(title = label, x = NULL, y = ylab, colour = "Partner") +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold"))
  })
  plot <- patchwork::wrap_plots(unname(panels), ncol = ncol, guides = "collect") +
    patchwork::plot_annotation(
      title = "Local effects with 95% confidence intervals",
      caption = "Open, faded points indicate fewer than three trees in the cell."
    ) &
    ggplot2::theme(legend.position = "bottom")
  list(plot = plot, width = max(6, 4.6 * ncol), height = 1.4 + 3.2 * ceiling(length(panels) / ncol))
}
