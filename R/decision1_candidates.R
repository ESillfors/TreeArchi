# Admit components before calculated traits. An additive constraint forbids the
# whole triple, whereas a declared ratio conflicts with either component.
decision1_candidates <- function(result, original, x) {
  predictors <- setdiff(result$traits, result$response)
  inputs <- result$derived_from
  later <- names(inputs)
  if (length(result$height_identity)) later <- c("ch_raw", later)
  order <- c(setdiff(predictors, later), intersect(later, predictors))
  raw <- scale(original[result$included, , drop = FALSE])
  analysis <- scale(x[result$included, , drop = FALSE])
  independent <- function(z, vars) qr(z[, vars, drop = FALSE], tol = 1e-10)$rank == length(vars)
  kept <- character()
  reasons <- stats::setNames(rep("No mathematical conflict", length(predictors)), predictors)
  for (v in order) {
    proposed <- c(kept, v)
    linked <- intersect(inputs[[v]], kept)
    if (length(linked)) {
      reasons[v] <- paste("Calculated from", paste(linked, collapse = ", "))
    } else if (length(result$height_identity) && all(result$height_identity %in% proposed)) {
      reasons[v] <- "Height = crown start height + crown depth"
    } else if (!independent(raw, proposed)) {
      reasons[v] <- "Exact linear dependence in original units"
    } else if (!independent(analysis, proposed)) {
      reasons[v] <- "Exact linear dependence on analysis scale"
    } else {
      kept <- proposed
    }
  }
  selected <- intersect(predictors, kept)
  table <- data.frame(trait = predictors, status = ifelse(predictors %in% kept, "Kept", "Removed"),
                      reason = unname(reasons))
  list(retained = selected, sets = list(Starting = selected), table = table)
}

amazonface_dependencies <- function(traits) {
  inputs <- list(bar = c("sba_degrees", "ba2"), cdhr = c("cd_raw", "ch_raw"),
                 dhr = c("dbh_m", "tree_height_m"))
  inputs <- lapply(inputs[intersect(names(inputs), traits)], intersect, y = traits)
  inputs <- inputs[lengths(inputs) > 0L]
  if (length(inputs)) inputs
}
