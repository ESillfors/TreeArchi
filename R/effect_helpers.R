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
                        within_group = FALSE, include_singles = FALSE, all_pairs = FALSE) {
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
    if (all_pairs) partners <- setdiff(vars, focal)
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
  grid <- evaluate_effects(model, effect_grid(dat, terms, all_pairs = TRUE))
  b <- fixed_coefficients(model)
  grid$beta_main <- unname(b[grid$focal_var])
  grid$beta_main[is.na(grid$beta_main)] <- 0
  grid$beta_quad <- unname(b[mk_sq(grid$focal_var)])
  grid$beta_quad[is.na(grid$beta_quad)] <- 0
  pair <- paste(grid$focal_var, grid$partner_var, sep = ":")
  reverse <- paste(grid$partner_var, grid$focal_var, sep = ":")
  grid$beta_int <- unname(b[ifelse(pair %in% names(b), pair, reverse)])
  grid$beta_int[is.na(grid$beta_int)] <- 0
  # For this quadratic model the derivative is affine in the predictors.
  # Its value at their means equals the mean over the fitted observations.
  vars <- model_predictors(terms)
  means <- lapply(dat[vars], mean)
  overall <- vapply(vars, function(v) local_effect_ci(model, v, means)$estimate, numeric(1))
  grid$overall_local_beta <- unname(overall[grid$focal_var])
  grid
}
