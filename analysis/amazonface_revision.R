# Run locally with the corrected input and the development version of TreeArchi.
data_path <- "path/to/corrected_data.csv"
out_base <- "path/to/revision_results"
id_col <- "tls_id"  # Column containing the numeric tree identifiers.
run_height_dbh <- FALSE  # TODO 5a: wait for reference/height_dbh_groups.R.

library(TreeArchi)

stopifnot(file.exists(data_path))
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
root <- file.path(out_base, format(Sys.time(), "revision_%Y%m%d_%H%M%S"))
if (!dir.create(root)) stop("Cannot create a new analysis directory.")
writeLines(capture.output(sessionInfo()), file.path(root, "SESSION_INFO.txt"))
write.csv(data.frame(input = basename(data_path), md5 = unname(tools::md5sum(data_path))),
          file.path(root, "INPUT_MD5.csv"), row.names = FALSE)

response <- "projected_area_m2"
forced <- "tree_vol_m3"
predictors <- c("tree_height_m", "alpha_volume_m3", "sbd", "csh_raw",
                "sba_degrees", "ba2", "branch_len")
setup <- setup_treearchi_data(data_path, root, traits = c(response, forced, predictors),
                              id_col = id_col)
trees <- setup$data
if (nrow(trees) != 270L) stop("Expected 270 trees in the corrected file.")
if (!all(c("plot", "genus") %in% names(trees))) stop("Required plot or genus column is missing.")
if (anyNA(trees$plot) || any(!nzchar(trimws(trees$plot)))) stop("Missing plot membership.")
rows <- match(c("3002", "6003", "3010"), trees[[id_col]])
if (anyNA(rows)) stop("Check id_col. Expected tree IDs 3002, 6003 and 3010.")
if (!isTRUE(all.equal(trees$tree_height_m[rows[1:2]], c(11.75, 26.11), tolerance = 1e-10))) {
  stop("Check corrected heights for IDs 3002 and 6003.")
}
# T83_plot4 is ID 3010. Plot membership always comes from the plot column.
trees$genus[rows[3]] <- "Unknown_3010"
stopifnot(sum(trees$genus == "Unknown_3010", na.rm = TRUE) == 1L)
input <- file.path(root, "MODEL_INPUT.csv")
write.csv(trees, input, row.names = FALSE)

main_fit <- function(vars, folder, path = input) {
  run_treearchi_mlr(
    data_path = path, out_base = file.path(root, folder), id_col = id_col,
    response_var = response, forced_var = forced, predictor_vars = vars,
    random_effect_var = "genus", beam_width = 10L, bic_window = 2
  )
}

main <- main_fit(predictors, "01_main")
no_crown <- main_fit(setdiff(predictors, c("alpha_volume_m3", "branch_len")), "02_no_crown")
keys <- c("focal_var", "partner_var", "focal_class", "partner_class")
comparison <- merge(main$local_effects, no_crown$local_effects, by = keys, all = TRUE,
                    suffixes = c("_with_crown", "_without_crown"))
write.csv(comparison, file.path(root, "COMPARE_WITH_WITHOUT_CROWN_SIZE.csv"), row.names = FALSE)

plots <- run_treearchi_group_mlr(
  input, file.path(root, "03_plots"), response, "plot", id_col = id_col,
  predictor_vars = c(predictors, forced), selected_terms = main$model_result$selected$terms,
  group_slopes = c("tree_height_m", "alpha_volume_m3")
)

# TODO 5a: replace the current global grouping only after the reference
# script arrives and compare every tree with the published classifications.
# Keep this comparison disabled for manuscript runs until then.
if (run_height_dbh) {
  grouped <- make_treearchi_shift_groups(trees)
  group_path <- file.path(root, "HEIGHT_DBH_INPUT.csv")
  write.csv(grouped, group_path, row.names = FALSE)
  no_height <- setdiff(predictors, "tree_height_m")
  reduced <- main_fit(no_height, "04_no_height", group_path)
  shifts <- run_treearchi_group_mlr(
    group_path, file.path(root, "04_height_dbh"), response, "height_dbh_shift_group",
    id_col = id_col, predictor_vars = c(no_height, forced),
    selected_terms = reduced$model_result$selected$terms
  )
}
writeLines(capture.output(sessionInfo()), file.path(root, "SESSION_INFO.txt"))
message("Analysis outputs in ", root)
