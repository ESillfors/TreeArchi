core_tree_size_vars <- c(
  "dbh_m",
  "tree_vol_m3",
  "trunk_vol_m3",
  "base_vol_0_10",
  "AGB_TLS",
  "sbr"
)

height_vars <- c("tree_height_m")

crown_size_vars <- c(
  "projected_area_m2",
  "alpha_volume_m3",
  "cd_raw",
  "branch_len",
  "branch_vol_m3",
  "clvr_m.2"
)

mediator_vars <- c(
  "sbl",
  "sbd",
  "csh_raw",
  "ch_raw"
)

shape_vars <- c(
  "sba_degrees",
  "ba2",
  "bar",
  "cdhr",
  "rvr",
  "dhr"
)

angles_vars <- c("sba_degrees", "ba2")
unitless_vars <- c("bar", "rvr", "cdhr")

metric_vars_allow <- c(
  "AGB_TLS",
  "dbh_m", "tree_height_m", "csh_raw", "ch_raw", "sbl", "sbd", "sbr",
  "branch_len", "clvr_m.2", "branch_vol_m3", "cd_raw",
  "projected_area_m2", "alpha_volume_m3",
  "tree_vol_m3", "trunk_vol_m3", "base_vol_0_10"
)
