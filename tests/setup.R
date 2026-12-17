library(TreeArchi)
out <- tempfile()
csv <- function(...) {
  path <- tempfile(fileext = ".csv")
  writeLines(enc2utf8(c(...)), path, useBytes = TRUE)
  path
}
fails <- function(expr, pattern) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  if (!grepl(pattern, msg)) stop("Expected ", pattern, ", got ", msg)
}
path <- csv('\ufeffid;"odd name";note', '001;11.754321;"a;b"',
            '002;1,2E-05;"two', 'lines"', '003;1.2e-05;"a ""quote"""')
x <- setup_treearchi_data(path, out, "odd name", id_col = "id",
                           labels = c("odd name" = 'A "label" (m\u00b2)'))
stopifnot(identical(x$data[["odd name"]], c(11.754321, 1.2e-5, 1.2e-5)),
          identical(x$ids, c("001", "002", "003")), x$data$note[1] == "a;b",
          x$data$note[2] == "two\nlines", !length(x$log_vars),
          identical(readRDS(file.path(x$out_dir, "setup.rds")), x),
          file.exists(file.path(x$out_dir, "trait_summary.csv")),
          "Field separator: ;" %in% readLines(file.path(x$out_dir, "DATA_CHECK.txt")))
source(file.path(x$out_dir, "setup.R"), local = TRUE, encoding = "UTF-8")
stopifnot(identical(x$labels, setup$labels), identical(x$data, setup$data),
          x$out_dir != setup$out_dir)
z <- setup_treearchi_data(csv('a,"b;c"', '"1,2","a,b"', 'Inf,x'), out, "a")
stopifnot(z$data$a[1] == 1.2, z$trait_summary$non_finite == 1,
          identical(z$ids, 1:2), z$labels[["a"]] == "a",
          "Field separator: ," %in% readLines(file.path(z$out_dir, "DATA_CHECK.txt")))
miss <- c("", "NA", "N/A", "NaN", "NULL", "na", "n/a")
m <- setup_treearchi_data(csv("a,b", paste0(miss, ",001"), "1,001", "1,001"), out, "a")
stopifnot(m$n_obs == 9, m$n_complete == 2, all(is.na(m$data$a[1:7])),
          m$trait_summary$constant, m$trait_summary$missing == 7, all(m$data$b == "001"))
for (row in c("1", '1,"two,three",4')) {
  fails(setup_treearchi_data(csv("a,b", "2,b", row), out, "a"), "record 2.*expected 2")
}
fails(setup_treearchi_data(csv("a;b", "1;2;3"), out, "a"), "3 fields")
for (v in c("oops", "1.2,3", "1,2.3")) {
  fails(setup_treearchi_data(csv("a;b", paste0(v, ";1")), out, "a"), "Invalid numeric")
}
fails(setup_treearchi_data(csv("a,b", "0,-2"), out, c("a","b"), c("a","b")),
      "a .*min = 0.*b .*min = -2")
fails(setup_treearchi_data(csv("a", "Inf"), out, "a", "a"), "finite")
fails(setup_treearchi_data(csv("a,b", "1,", "2,y"), out, "a", id_col = "b"), "Missing")
fails(setup_treearchi_data(csv("a,b", "1,y", "2,y"), out, "a", id_col = "b"), "Duplicated")
traits <- TreeArchi:::amazon_traits
full <- csv(paste(traits, collapse = ","), paste(seq_along(traits), collapse = ","))
a <- setup_treearchi_data(full, out, preset = "amazonface")
stopifnot(a$n_traits == 20, identical(a$log_vars, traits[7:20]),
          a$labels[["cdhr"]] == "Crown spread")
pick <- c("dbh_m", "cdhr")
b <- setup_treearchi_data(full, out, pick, NULL, NULL, preset = "amazonface")
stopifnot(!length(b$log_vars), identical(unname(b$labels), pick))
d <- setup_treearchi_data(full, out, pick, "cdhr", c(dbh_m = "custom"), preset = "amazonface")
stopifnot(identical(d$log_vars, "cdhr"), identical(unname(d$labels), c("custom", "Crown spread")))
defaults <- TreeArchi:::setup_options(traits, pick, "amazonface")
stopifnot(identical(defaults$log_vars, "dbh_m"), identical(names(defaults$labels), pick))
fails(setup_treearchi_data(full, out, "absent", preset = "amazonface"), "absent")
warned <- FALSE
partial <- withCallingHandlers(setup_treearchi_data(csv("dbh_m", "1"), out, preset = "amazonface"),
  warning = function(w) {
    warned <<- grepl("sba_degrees.*AGB_TLS", conditionMessage(w))
    invokeRestart("muffleWarning")
  })
stopifnot(warned, identical(partial$traits, "dbh_m"))
if (!interactive()) fails(select_treearchi_data(), "interactive")
single <- setup_treearchi_data(csv("dbh_m", "1", "", '""', "3"), out, "dbh_m")
stopifnot(identical(single$data$dbh_m, c(1, NA_real_, NA_real_, 3)))
fails(setup_treearchi_data(csv("a,b", "1,2", "3,4,"), out, "a"), "record 2.*3 fields")
fails(setup_treearchi_data(csv("a,b", '1,"two', 'lines"', "2"), out, "a"), "record 2.*1 fields")
fails(suppressWarnings(setup_treearchi_data(csv("other", "1"), out, preset = "amazonface")),
      "at least one trait")
