flip_test <- function(model, dat, response, x_vars) {
  fixed_terms <- attr(stats::terms(fixed_formula(stats::formula(model))), "term.labels")
  fixed_terms <- fixed_terms[fixed_terms != ""]
  fixed_terms <- fixed_terms[!grepl(":", fixed_terms, fixed = TRUE)]
  fixed_terms <- fixed_terms[!grepl("^I\\(.+\\^2\\)$", fixed_terms)]
  fixed_terms <- intersect(fixed_terms, x_vars)
  fixed_terms <- fixed_terms[fixed_terms %in% names(dat)]
  fixed_terms <- fixed_terms[vapply(fixed_terms, function(v) is.numeric(dat[[v]]), logical(1))]

  if (length(fixed_terms) == 0) return(tibble::tibble())

  td <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)

  out <- lapply(fixed_terms, function(pred) {
    dd <- dat %>%
      dplyr::select(dplyr::all_of(c(response, pred))) %>%
      tidyr::drop_na() %>%
      dplyr::filter(is.finite(.data[[response]]), is.finite(.data[[pred]]))

    if (nrow(dd) < 10) return(NULL)

    m_raw <- stats::lm(dd[[response]] ~ dd[[pred]])
    raw_slope <- unname(stats::coef(m_raw)[2])

    row_beta <- td %>% dplyr::filter(term == pred)
    adj_slope <- if (nrow(row_beta) > 0) unname(row_beta$estimate[1]) else NA_real_

    tibble::tibble(
      predictor = pred,
      raw_slope = raw_slope,
      adj_slope = adj_slope,
      flip = ifelse(is.finite(raw_slope) && is.finite(adj_slope), sign(raw_slope) != sign(adj_slope), NA)
    )
  })

  dplyr::bind_rows(out)
}

make_3class_means <- function(x) {
  out_class <- rep(NA_character_, length(x))
  ok <- is.finite(x)

  if (sum(ok) < 3) {
    return(list(
      class = factor(out_class, levels = c("low", "medium", "high")),
      means = c(low = NA_real_, medium = NA_real_, high = NA_real_)
    ))
  }

  rank_grp <- dplyr::ntile(x[ok], 3)
  out_class[ok] <- c("low", "medium", "high")[rank_grp]
  out_class <- factor(out_class, levels = c("low", "medium", "high"))

  means <- tapply(x, out_class, mean, na.rm = TRUE)
  means <- c(
    low = unname(means["low"]),
    medium = unname(means["medium"]),
    high = unname(means["high"])
  )

  list(class = out_class, means = means)
}

# Squares and interactions can survive deletion of their main effects.
model_predictors <- function(terms) {
  unique(sub("^I[(](.+)\\^2[)]$", "\\1", unlist(strsplit(terms, ":", fixed = TRUE), use.names = FALSE)))
}

# Main and group tables use the same reference levels and term order.
effect_grid <- function(dat, terms, in_group = rep(TRUE, nrow(dat)),
                        within_group = FALSE, include_singles = FALSE) {
  vars <- model_predictors(terms)
  pairs <- strsplit(terms[grepl(":", terms, fixed = TRUE)], ":", fixed = TRUE)
  rows <- if (within_group) in_group else rep(TRUE, nrow(dat))
  refs <- lapply(dat[rows, vars, drop = FALSE], make_3class_means)
  member <- in_group[rows]
  levels3 <- c("low", "medium", "high")
  grids <- list()
  for (focal in vars) {
    partners <- unlist(lapply(pairs, function(pair) {
      if (focal %in% pair) setdiff(pair, focal)
    }), use.names = FALSE)
    if (include_singles || !length(partners)) partners <- c(partners, NA_character_)
    for (partner in partners) {
      single <- is.na(partner)
      g <- expand.grid(focal_class = levels3, partner_class = if (single) NA_character_ else levels3,
                       stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
      g$focal_var <- focal
      g$partner_var <- partner
      g$focal_mean <- unname(refs[[focal]]$means[g$focal_class])
      g$partner_mean <- if (single) NA_real_ else unname(refs[[partner]]$means[g$partner_class])
      # Count the actual rank-based cells at the same cutpoints as the means.
      fc <- refs[[focal]]$class[member]
      counts <- if (single) table(fc) else table(fc, refs[[partner]]$class[member])
      g$n_cell <- as.integer(counts)
      grids[[length(grids) + 1L]] <- g
    }
  }
  grid <- dplyr::bind_rows(grids)
  info <- attr(dat, "transforms")
  grid$focal_original <- reference_original(grid$focal_mean, grid$focal_var, info)
  grid$partner_original <- reference_original(grid$partner_mean, grid$partner_var, info)
  grid$extrapolation <- grid$n_cell < 3L
  tibble::as_tibble(grid)
}

effect_at <- function(grid, i) {
  focal <- grid$focal_var[i]
  partner <- grid$partner_var[i]
  if (is.na(partner)) return(stats::setNames(list(grid$focal_mean[i]), focal))
  stats::setNames(list(grid$focal_mean[i], grid$partner_mean[i]), c(focal, partner))
}

evaluate_effects <- function(model, grid, dummy = list()) {
  ci <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
    at <- c(effect_at(grid, i), dummy)
    local_effect_ci(model, grid$focal_var[i], at)
  }))
  grid$local_beta <- ci$estimate
  grid$se <- ci$se
  grid$lower <- ci$lower
  grid$upper <- ci$upper
  grid
}

compute_local_effects_table <- function(model, dat) {
  terms <- attr(stats::terms(fixed_formula(stats::formula(model))), "term.labels")
  grid <- evaluate_effects(model, effect_grid(dat, terms))
  b <- lme4::fixef(model)
  grid$beta_main <- unname(b[grid$focal_var])
  grid$beta_main[is.na(grid$beta_main)] <- 0
  grid$beta_quad <- unname(b[mk_sq(grid$focal_var)])
  grid$beta_quad[is.na(grid$beta_quad)] <- 0
  pair <- paste(grid$focal_var, grid$partner_var, sep = ":")
  reverse <- paste(grid$partner_var, grid$focal_var, sep = ":")
  grid$beta_int <- unname(b[ifelse(pair %in% names(b), pair, reverse)])
  # For this quadratic model the derivative is affine in the predictors.
  # Its value at their means equals the mean over the fitted observations.
  vars <- model_predictors(terms)
  means <- lapply(dat[vars], mean)
  overall <- vapply(vars, function(v) local_effect_ci(model, v, means)$estimate, numeric(1))
  grid$overall_local_beta <- unname(overall[grid$focal_var])
  grid
}

summarise_local_effects <- function(local_df) {
  if (is.null(local_df) || nrow(local_df) == 0) {
    return(tibble::tibble())
  }

  focals <- unique(local_df$focal_var)
  out <- list()

  for (focal in focals) {
    d0 <- local_df %>% dplyr::filter(focal_var == focal)
    if (nrow(d0) == 0) next

    overall_val <- unique(d0$overall_local_beta)
    overall_val <- overall_val[is.finite(overall_val)]
    overall_val <- if (length(overall_val) > 0) overall_val[1] else NA_real_

    d_self <- d0 %>%
      dplyr::mutate(
        partner_rank = dplyr::case_when(
          is.na(partner_class) ~ 1L,
          partner_class == "medium" ~ 1L,
          TRUE ~ 2L
        )
      ) %>%
      dplyr::arrange(partner_rank) %>%
      dplyr::group_by(focal_class) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()

    low_val  <- if ("low" %in% d_self$focal_class) d_self$local_beta[d_self$focal_class == "low"][1] else NA_real_
    mid_val  <- if ("medium" %in% d_self$focal_class) d_self$local_beta[d_self$focal_class == "medium"][1] else NA_real_
    high_val <- if ("high" %in% d_self$focal_class) d_self$local_beta[d_self$focal_class == "high"][1] else NA_real_

    out[[length(out) + 1]] <- tibble::tibble(
      term = focal,
      overall_local_beta = overall_val,
      low_local_beta = low_val,
      mid_local_beta = mid_val,
      high_local_beta = high_val
    )
  }

  dplyr::bind_rows(out)
}
