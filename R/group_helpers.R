# Validate the selected fixed terms before building a group formula. Accept
# either orientation of an interaction without changing the model's order.
group_spec <- function(selected_terms, group_slopes, group_extra_terms) {
  if (is.character(selected_terms) && length(selected_terms) == 1L &&
      grepl("\\.csv$", selected_terms, ignore.case = TRUE) && file.exists(selected_terms)) {
    selected_terms <- utils::read.csv(selected_terms, colClasses = "character")$selected_terms
  }
  if (!is.character(selected_terms) || !length(selected_terms) || anyNA(selected_terms)) {
    stop("Supply selected_terms from the main model or its selected_terms.csv file.")
  }
  terms <- unique(gsub("[[:space:]]", "", selected_terms))
  main <- terms[terms == make.names(terms)]
  predictors <- model_predictors(terms)
  if (!length(predictors) || any(predictors != make.names(predictors)) ||
      !all(term_keys(terms) %in% term_keys(build_int_quad_terms(predictors)))) {
    stop("selected_terms must contain only main effects, squares and two-way interactions.")
  }
  if (is.null(group_slopes)) group_slopes <- main
  if (!is.character(group_slopes) || !all(group_slopes %in% main)) {
    stop("Each group_slopes variable must be a main effect in selected_terms.")
  }
  if (!is.character(group_extra_terms) || anyNA(group_extra_terms)) {
    stop("Supply group_extra_terms as a character vector.")
  }
  extra <- unique(gsub("[[:space:]]", "", group_extra_terms))
  pos <- match(term_keys(extra), term_keys(terms))
  if (anyNA(pos) || any(extra %in% main)) {
    stop("Each group_extra_terms entry must be a square or interaction in selected_terms.")
  }
  list(terms = terms, predictors = predictors, slopes = unique(group_slopes), extra = terms[pos])
}

group_term_tests <- function(model, dat, group_var, response_var, rand_terms) {
  labels <- attr(stats::terms(fixed_formula(stats::formula(model))), "term.labels")
  idx <- which(vapply(strsplit(labels, ":", fixed = TRUE), function(x) group_var %in% x, logical(1)))
  if (inherits(model, "lmerModLmerTest")) {
    a <- as.data.frame(stats::anova(model, ddf = "Satterthwaite"))
    rows <- match(labels[idx], rownames(a))
    return(tibble::tibble(term = labels[idx], method = "Satterthwaite F",
                          statistic = a[["F value"]][rows], df = a$NumDF[rows],
                          denominator_df = a$DenDF[rows], p.value = a[["Pr(>F)"]][rows]))
  }

  # Drop exactly the columns assigned to a term. Removing a formula term
  # alone can silently recode the remaining factor interactions.
  X <- stats::model.matrix(model)
  dplyr::bind_rows(lapply(idx, function(i) {
    use <- attr(X, "assign") != i & attr(X, "assign") != 0
    cols <- make.unique(c(names(dat), paste0(".fixed", seq_len(sum(use)))))
    cols <- cols[seq_along(which(use)) + ncol(dat)]
    reduced <- dat
    reduced[cols] <- as.data.frame(X[, use, drop = FALSE])
    fit <- fit_model(make_formula(response_var, cols, rand_terms), reduced, na_action = stats::na.fail)
    df <- sum(attr(X, "assign") == i)
    if (inherits(model, "lm")) {
      statistic <- (stats::deviance(fit) - stats::deviance(model)) / df / stats::sigma(model)^2
      den <- stats::df.residual(model)
      return(tibble::tibble(term = labels[i], method = "Partial F", statistic = statistic,
                            df = df, denominator_df = den,
                            p.value = stats::pf(statistic, df, den, lower.tail = FALSE)))
    }
    lr <- 2 * as.numeric(stats::logLik(model) - stats::logLik(fit))
    tibble::tibble(term = labels[i], method = "Likelihood ratio", statistic = lr,
                   df = df, denominator_df = NA_real_,
                   p.value = stats::pchisq(lr, df, lower.tail = FALSE))
  }))
}

# Group comparisons use one pooled grid and an equally weighted group mean.
group_effect_tables <- function(model, dat, terms, group_var, lmh_within_group) {
  groups <- levels(dat[[group_var]])
  coding <- stats::contrasts(dat[[group_var]])
  dummies <- lapply(groups, function(g) {
    stats::setNames(as.list(coding[g, ]), paste0(group_var, colnames(coding)))
  })
  pooled <- local <- weights <- vector("list", length(groups))
  for (j in seq_along(groups)) {
    member <- dat[[group_var]] == groups[j]
    grid <- effect_grid(dat, terms, member, include_singles = TRUE)
    grid$group_level <- groups[j]
    pooled[[j]] <- grid
    weights[[j]] <- vapply(seq_len(nrow(grid)), function(i) {
      local_effect_weights(model, grid$focal_var[i], c(effect_at(grid, i), dummies[[j]]))
    }, fixed_coefficients(model))
    if (lmh_within_group) {
      grid <- effect_grid(dat, terms, member, within_group = TRUE, include_singles = TRUE)
      grid$group_level <- groups[j]
    }
    local[[j]] <- evaluate_effects(model, grid, dummies[[j]])
  }

  average <- Reduce("+", weights) / length(groups)
  differences <- lapply(seq_along(groups), function(j) {
    grid <- pooled[[j]]
    contrast <- weights[[j]] - average
    ci <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
      lincomb_ci(model, contrast[, i], grid$focal_var[i], level = 0.95)
    }))
    grid$group_effect <- drop(fixed_coefficients(model) %*% weights[[j]])
    grid$mean_effect <- drop(fixed_coefficients(model) %*% average)
    grid$difference <- ci$estimate
    grid$se <- ci$se
    grid$lower <- ci$lower
    grid$upper <- ci$upper
    grid
  })

  effects <- dplyr::bind_rows(local)
  single <- is.na(effects$partner_var)
  effects$effect_type <- ifelse(single, "single", "interaction")
  effects$effect_id <- ifelse(single, paste0("SINGLE_EFFECT_", effects$focal_var),
                              paste0("INTERACTION_EFFECT_", effects$focal_var, "_BY_", effects$partner_var))
  effects$focal_value <- effects$focal_mean
  effects$partner_value <- effects$partner_mean
  effects$focal_pretty <- label_term(effects$focal_var)
  effects$partner_pretty <- NA_character_
  effects$partner_pretty[!single] <- label_term(effects$partner_var[!single])
  effects$focal_clean <- short_pretty(effects$focal_pretty)
  effects$partner_clean <- short_pretty(effects$partner_pretty)
  effects$group_label <- paste(group_var, effects$group_level)
  response <- all.vars(stats::formula(model))[1]
  tr <- attr(dat, "transforms")
  logged_response <- response %in% tr$variable[tr$logged]
  effects$approx_pct <- if (logged_response) 100 * effects$local_beta else NA_real_
  effects$exact_pct <- if (logged_response) 100 * expm1(effects$local_beta) else NA_real_
  list(local = effects, differences = dplyr::bind_rows(differences))
}

save_group_lines <- function(d, group_var, file) {
  levels3 <- c("low", "medium", "high")
  d$focal_class <- factor(d$focal_class, levels3)
  d$partner_class <- factor(d$partner_class, levels3)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$focal_class, .data$local_beta,
                                        colour = .data$group_level, group = .data$group_level)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = .08) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~partner_class, nrow = 1) +
    ggplot2::labs(title = paste(d$focal_clean[1], "effect by", d$partner_clean[1]),
                  x = d$focal_pretty[1], y = "Local marginal effect (95% CI)", colour = group_var) +
    theme_effect(base_size = 16)
  safe_ggsave(file, p, 14, 6)
}
