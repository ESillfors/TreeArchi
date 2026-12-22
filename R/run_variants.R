run_pure_bic <- function(dat0, response, forced_var, x_vars, rand_terms,
                         beam_width = 1L, bic_window = 2, out_dir = NULL,
                         hierarchy = c("none", "strong")) {
  if (!forced_var %in% x_vars) x_vars <- c(x_vars, forced_var)
  form <- make_formula(response, unique(x_vars), rand_terms)
  fit_variant(dat0, response, forced_var, form, rand_terms, beam_width, bic_window, out_dir, hierarchy)
}

run_interaction_bic <- function(datC, response, forced_var, x_vars, rand_terms,
                                beam_width = 1L, bic_window = 2, out_dir = NULL,
                                hierarchy = c("none", "strong")) {
  if (!forced_var %in% x_vars) x_vars <- c(x_vars, forced_var)
  form <- make_formula(response, paste0("(", paste(x_vars, collapse = " + "), ")^2"), rand_terms)
  fit_variant(datC, response, forced_var, form, rand_terms, beam_width, bic_window, out_dir, hierarchy)
}

run_interaction_quadratic_bic <- function(datQ, response, forced_var, x_vars, rand_terms,
                                          beam_width = 1L, bic_window = 2, out_dir = NULL,
                                          hierarchy = c("none", "strong")) {
  if (!forced_var %in% x_vars) x_vars <- c(x_vars, forced_var)
  form <- make_formula(response, build_int_quad_terms(x_vars), rand_terms)
  fit_variant(datQ, response, forced_var, form, rand_terms, beam_width, bic_window, out_dir, hierarchy)
}

fit_variant <- function(dat, response, forced_var, form, rand_terms, beam_width, bic_window, out_dir, hierarchy) {
  labels <- attr(stats::terms(fixed_formula(form)), "term.labels")
  selected <- select_hierarchical_beam(
    dat, response, forced = forced_var, candidates = setdiff(labels, forced_var),
    rand_terms = rand_terms, beam_width = beam_width, bic_window = bic_window,
    out_dir = out_dir, hierarchy = match.arg(hierarchy, c("none", "strong"))
  )
  list(full_model = fit_lmer(form, dat, na_action = stats::na.fail), selected = selected)
}
