run_pure_bic <- function(dat0, response, forced_var, x_vars, rand_terms,
                         out_dir = NULL) {
  if (!forced_var %in% x_vars) x_vars <- c(x_vars, forced_var)
  form <- make_formula(response, unique(x_vars), rand_terms)
  fit_variant(dat0, response, forced_var, form, rand_terms, out_dir)
}

run_interaction_bic <- function(datC, response, forced_var, x_vars, rand_terms,
                                out_dir = NULL) {
  if (!forced_var %in% x_vars) x_vars <- c(x_vars, forced_var)
  form <- make_formula(response, paste0("(", paste(x_vars, collapse = " + "), ")^2"), rand_terms)
  fit_variant(datC, response, forced_var, form, rand_terms, out_dir)
}

run_interaction_quadratic_bic <- function(datQ, response, forced_var, x_vars, rand_terms,
                                          out_dir = NULL) {
  if (!forced_var %in% x_vars) x_vars <- c(x_vars, forced_var)
  form <- make_formula(response, build_int_quad_terms(x_vars), rand_terms)
  fit_variant(datQ, response, forced_var, form, rand_terms, out_dir)
}

fit_variant <- function(dat, response, forced_var, form, rand_terms, out_dir) {
  labels <- attr(stats::terms(fixed_formula(form)), "term.labels")
  selected <- select_backward_bic(
    dat, response, forced = forced_var, candidates = setdiff(labels, forced_var),
    rand_terms = rand_terms, out_dir = out_dir
  )
  list(full_model = fit_model(form, dat, na_action = stats::na.fail), selected = selected)
}
