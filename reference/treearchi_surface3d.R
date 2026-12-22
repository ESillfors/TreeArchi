# Rotatable 3D views of the final TreeArchi model, for each interaction:
#   PRED3D_*   predicted projected crown area: a curved surface (shows the curvature)
#   EFFECT3D_* local effect on projected crown area: a flat, tilted plane
# Run in RStudio: plots open in the Viewer and are saved as html files
# (open in any browser) in the folder 06_effect_surfaces_3d inside the run folder.

library(plotly)

# Folder of the run (the one that contains 01_model, 04_diagnostics, ...)
run_dir <- "C:/Users/testi/Desktop/TreeArchi_GITHUB_TEST/SET_set1_projected_area_m2_FORCED_tree_vol_m3_20261221_214242"
make_predictions <- TRUE   # curved surfaces of predicted crown area
make_effects     <- TRUE   # flat planes of the local effect

find_file <- function(name) {
  f <- list.files(run_dir, pattern = paste0("^", name, "$"), recursive = TRUE, full.names = TRUE)
  if (length(f) == 0) stop("File not found in run_dir: ", name)
  f[1]
}
fe  <- read.csv(find_file("fixed_effects.csv"))       # model coefficients
sh  <- read.csv(find_file("SHIFT_LOGSELECTIVE.csv"))  # log centres
dv  <- read.csv(find_file("diagnostic_values.csv"))   # the 270 trees as used in the model

b    <- setNames(fe$estimate, fe$term)
ctr  <- setNames(sh$centre, sh$variable)
resp <- "projected_area_m2"
key  <- c(tree_vol_m3 = "v", tree_height_m = "h", alpha_volume_m3 = "a")
lab  <- c(tree_vol_m3 = "Tree volume (m³)", tree_height_m = "Tree height (m)",
          alpha_volume_m3 = "Alpha volume (m³)")
short <- c(tree_vol_m3 = "tree volume", tree_height_m = "tree height", alpha_volume_m3 = "alpha volume")
tick_at <- list(tree_vol_m3 = c(0.03, 0.1, 0.3, 1, 3, 10), tree_height_m = c(10, 15, 20, 30),
                alpha_volume_m3 = c(10, 30, 100, 300, 1000), area = c(3, 10, 30, 100, 300, 1000))

# ---- Model (fixed part), centred log scale; 0 = geometric mean -------------
eta <- function(v = 0, h = 0, a = 0, cs = 0, bl = 0) {
  unname(b["(Intercept)"] + b["tree_vol_m3"] * v + b["tree_height_m"] * h +
    b["alpha_volume_m3"] * a + b["csh_raw"] * cs + b["branch_len"] * bl +
    b["I(tree_height_m^2)"] * h^2 + b["I(alpha_volume_m3^2)"] * a^2 +
    b["I(tree_vol_m3^2)"] * v^2 + b["tree_height_m:alpha_volume_m3"] * h * a +
    b["tree_vol_m3:tree_height_m"] * v * h + b["tree_vol_m3:alpha_volume_m3"] * v * a)
}
# Local effect (elasticity): % change in crown area per 1 % change in the focal variable
effect <- function(focal, v = 0, h = 0, a = 0) {
  unname(switch(focal,
    tree_height_m   = b["tree_height_m"] + 2 * b["I(tree_height_m^2)"] * h +
                      b["tree_height_m:alpha_volume_m3"] * a + b["tree_vol_m3:tree_height_m"] * v,
    alpha_volume_m3 = b["alpha_volume_m3"] + 2 * b["I(alpha_volume_m3^2)"] * a +
                      b["tree_height_m:alpha_volume_m3"] * h + b["tree_vol_m3:alpha_volume_m3"] * v,
    tree_vol_m3     = b["tree_vol_m3"] + 2 * b["I(tree_vol_m3^2)"] * v +
                      b["tree_vol_m3:tree_height_m"] * h + b["tree_vol_m3:alpha_volume_m3"] * a))
}
# Each tree's distance from the model (genus deviation included)
resid <- dv[[resp]] - with(dv, eta(tree_vol_m3, tree_height_m, alpha_volume_m3, csh_raw, branch_len))

# ---- Shared helpers ----------------------------------------------------------
make_grid <- function(xv, yv, n = 60, too_far = 0.10) {
  xs <- seq(min(dv[[xv]]), max(dv[[xv]]), length.out = n)
  ys <- seq(min(dv[[yv]]), max(dv[[yv]]), length.out = n)
  g  <- expand.grid(x = xs, y = ys)
  sx <- diff(range(xs)); sy <- diff(range(ys))
  d  <- vapply(seq_len(nrow(g)), function(i)
    min(sqrt(((dv[[xv]] - g$x[i]) / sx)^2 + ((dv[[yv]] - g$y[i]) / sy)^2)), numeric(1))
  list(xs = xs, ys = ys, g = g, keep = d <= too_far,   # no surface where no trees are nearby
       X = exp(xs + ctr[[xv]]), Y = exp(ys + ctr[[yv]]))
}
as_zmat <- function(z, G) { z[!G$keep] <- NA; t(matrix(z, length(G$xs), length(G$ys))) }  # rows = y
ax <- function(t, ticks = NULL) {
  a <- list(title = list(text = t, font = list(size = 16)), tickfont = list(size = 13))
  if (is.null(ticks)) return(c(a, list(type = "linear")))
  c(a, list(type = "log", tickmode = "array", tickvals = ticks,
            ticktext = format(ticks, drop0trailing = TRUE, trim = TRUE)))
}
title_of <- function(main, sub) list(text = paste0(main, "<br><sup>", sub, "</sup>"), font = list(size = 18))

# ---- Curved surface: predicted projected crown area --------------------------
pred3d <- function(xv, yv) {
  G <- make_grid(xv, yv)
  args <- list(); args[[key[[xv]]]] <- G$g$x; args[[key[[yv]]]] <- G$g$y
  zmat <- as_zmat(exp(do.call(eta, args) + ctr[[resp]]), G)        # other predictors at their means
  # Trees at their own crown area, adjusted to the same conditions as the surface
  pa <- list(); pa[[key[[xv]]]] <- dv[[xv]]; pa[[key[[yv]]]] <- dv[[yv]]
  pts <- data.frame(x = exp(dv[[xv]] + ctr[[xv]]), y = exp(dv[[yv]] + ctr[[yv]]),
                    z = exp(do.call(eta, pa) + ctr[[resp]] + resid), id = dv$tls_id, above = resid > 0)
  plot_ly() |>
    add_surface(x = G$X, y = G$Y, z = zmat, showscale = FALSE, opacity = 0.92,
                colorscale = list(c(0, "#FFF3A3"), c(0.35, "#8FE3B0"), c(0.7, "#38C7A3"), c(1, "#00695C")),
                name = "Model", hoverinfo = "skip") |>
    add_markers(data = subset(pts, above), x = ~x, y = ~y, z = ~z, text = ~id,
                marker = list(size = 3.5, color = "#1B2A30"), name = "Tree above the surface",
                hovertemplate = "%{text}<br>%{z:.0f} m²<extra></extra>") |>
    add_markers(data = subset(pts, !above), x = ~x, y = ~y, z = ~z, text = ~id,
                marker = list(size = 3.5, color = "#B5541C", symbol = "circle-open"),
                name = "Tree below the surface", hovertemplate = "%{text}<br>%{z:.0f} m²<extra></extra>") |>
    layout(title = title_of(paste("Projected crown area by", short[[xv]], "and", short[[yv]]),
                            "model prediction, other variables at their means; trees adjusted to the same conditions"),
           legend = list(font = list(size = 14)),
           scene = list(xaxis = ax(lab[[xv]], tick_at[[xv]]), yaxis = ax(lab[[yv]], tick_at[[yv]]),
                        zaxis = ax("Projected crown area (m²)", tick_at$area)))
}

# ---- Flat plane: local effect on projected crown area -----------------------
effect3d <- function(focal, partner) {
  G <- make_grid(focal, partner)
  args <- list(focal = focal); args[[key[[focal]]]] <- G$g$x; args[[key[[partner]]]] <- G$g$y
  z <- do.call(effect, args); zmat <- as_zmat(z, G)
  pa <- list(focal = focal); pa[[key[[focal]]]] <- dv[[focal]]; pa[[key[[partner]]]] <- dv[[partner]]
  pts <- data.frame(x = exp(dv[[focal]] + ctr[[focal]]), y = exp(dv[[partner]] + ctr[[partner]]),
                    z = do.call(effect, pa), id = dv$tls_id)
  M <- max(abs(zmat), na.rm = TRUE)
  plot_ly() |>
    add_surface(x = G$X, y = G$Y, z = zmat, cmin = -M, cmax = M, cmid = 0,
                colorscale = list(c(0, "#B5541C"), c(0.25, "#E9A36B"), c(0.5, "#FFF3A3"),
                                  c(0.75, "#8FE3B0"), c(1, "#009688")),
                colorbar = list(title = list(text = "Effect"), tickfont = list(size = 12)),
                name = "Local effect", hoverinfo = "skip") |>
    add_surface(x = range(G$X), y = range(G$Y), z = matrix(0, 2, 2), opacity = 0.25,
                colorscale = list(c(0, "#5A6570"), c(1, "#5A6570")), showscale = FALSE,
                name = "Zero effect", hoverinfo = "skip") |>
    add_markers(data = pts, x = ~x, y = ~y, z = ~z, text = ~id,
                marker = list(size = 3.5, color = "#1B2A30"), name = "Trees",
                hovertemplate = "%{text}<br>effect %{z:.2f}<extra></extra>") |>
    layout(title = title_of(paste("Effect of", short[[focal]], "on projected crown area"),
                            paste0("across ", short[[focal]], " × ", short[[partner]], "; other variables at their means")),
           legend = list(font = list(size = 14)),
           scene = list(xaxis = ax(lab[[focal]], tick_at[[focal]]), yaxis = ax(lab[[partner]], tick_at[[partner]]),
                        zaxis = ax("Effect on crown area")))
}

# ---- Make, show and save ---------------------------------------------------------
out_dir <- file.path(run_dir, "06_effect_surfaces_3d")
dir.create(out_dir, showWarnings = FALSE)
save_plot <- function(w, name) {
  f <- file.path(out_dir, paste0(name, ".html"))
  # One file per plot when pandoc is available (it comes with RStudio);
  # otherwise the html needs the "_files" folder saved next to it.
  ok <- tryCatch({ htmlwidgets::saveWidget(w, f, selfcontained = TRUE); TRUE }, error = function(e) FALSE)
  if (!ok) htmlwidgets::saveWidget(w, f, selfcontained = FALSE)
  print(w)                                        # also show it in the Viewer
}
interactions <- list(c("tree_height_m", "alpha_volume_m3"),
                     c("tree_vol_m3",   "tree_height_m"),
                     c("tree_vol_m3",   "alpha_volume_m3"))
for (p in interactions) {
  if (make_predictions) save_plot(pred3d(p[1], p[2]), paste0("PRED3D_", p[1], "_BY_", p[2]))
  if (make_effects) {
    save_plot(effect3d(p[1], p[2]), paste0("EFFECT3D_", p[1], "_BY_", p[2]))
    save_plot(effect3d(p[2], p[1]), paste0("EFFECT3D_", p[2], "_BY_", p[1]))
  }
}
message("3D plots saved in: ", normalizePath(out_dir))
