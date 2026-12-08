#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Spatial location of the four mesenchymal states (Reviewer 2, comment 2;
# companion to figures/figS_stellate.R).
#   h  one tissue map per condition (representative mouse): every cell drawn
#      at its centroid, tumor-niche and liver-niche cells in two greys, the
#      four states in colour; the box marks the FOV enlarged in i
#   i  the boxed FOV of each map, enlarged, with a scale bar
#   all_mice  the same map for all 17 mice (selection-free view)
# Selection rule (declared in params.yml figures$stellate$spatial): the mouse
# with the most tumor-liver interface FOVs; in it, the FOV with the largest
# minimum count over the four states. Reads the stage-16 per-cell table and
# state assignment; no statistics here.
#
# Usage: Rscript figures/figS_stellate_spatial.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("plotting.R", "plot_descriptive.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
fs <- params$figures$stellate; sp <- fs$spatial
cond_levels <- condition_labels(params)
state_levels <- unname(unlist(params$stellate$state_labels))
cols <- c(unlist(sp$background_colours), unlist(fs$state_colours)[state_levels])
FIG <- "FigS_stellate"
flip <- isTRUE(params$figures$descriptive$flip_xy)    # as in Fig. 3 (ImageDimPlot orientation)
theme_set(theme_pub())

# Per-cell table (Updated_RNA preferred, as in stage 16) and states
inp <- function(src) results_path("16_stellate_cells", "00_input", paste0("cells_markers_", src, ".csv.gz"), root = root, paths = paths)
src <- if (file.exists(inp("updated_rna"))) "updated_rna" else if (file.exists(inp("atomx"))) "atomx" else
  stop("No stage-16 per-cell table: run scripts/16_stellate_cells.R extract")
d <- fread(inp(src), select = c("cell_key", "l2", "subcluster", "niche", "fov_id", "x_mm", "y_mm", "mouse_id", "condition"))
st <- fread(results_path("16_stellate_cells", "states", "subcluster_profiles_and_states.csv", root = root, paths = paths))
d[, compartment := fifelse(niche %chin% unlist(params$stellate$liver_niches), "Liver", "Tumor")]
d[, cls := fifelse(compartment == "Liver", "Liver-niche cell", "Tumor-niche cell")]
is_mes <- d$l2 == params$stellate$mesenchymal_label
d[is_mes, cls := st$state[match(paste(compartment, subcluster), paste(st$compartment, st$subcluster))]]
if (anyNA(d$cls)) stop("Mesenchymal cells without a state")
d[, cls := factor(cls, levels = names(cols))]
d[, `:=`(px = if (flip) y_mm else x_mm, py = if (flip) x_mm else y_mm)]
d[, `:=`(px = 1000 * px, py = 1000 * py)]                   # um

# Representative mouse and FOV per condition
fov <- d[, c(list(n = .N, liver_share = mean(compartment == "Liver")),
             setNames(lapply(state_levels, function(s) sum(cls == s)), state_levels)), by = .(condition, mouse_id, fov_id)]
lim <- unlist(sp$interface_liver_share)
fov[, interface := liver_share >= lim[1] & liver_share <= lim[2]]
fov[, `:=`(min_state = do.call(pmin, .SD), sum_state = Reduce(`+`, .SD)), .SDcols = state_levels]
mice <- fov[, .(interface_fovs = sum(interface), cells = sum(n)), by = .(condition, mouse_id)]
rep_mouse <- mice[order(condition, -interface_fovs, -cells)][, .SD[1], by = condition]
rep_fov <- fov[rep_mouse, on = .(condition, mouse_id)][order(condition, -min_state, -sum_state)][, .SD[1], by = condition]
rep_fov[, condition := factor(condition, levels = cond_levels)]
setorder(rep_fov, condition)
save_source_data(merge(rep_fov, rep_mouse[, .(mouse_id, interface_fovs)], by = "mouse_id")[order(condition)], FIG, "h_i_selection")

map <- function(x, title, bg_size, st_size, raster = TRUE) {
  bg <- x[as.integer(cls) <= 2]; fg <- x[as.integer(cls) > 2]
  layer <- function(data, size) if (raster) cell_points(aes(colour = cls), data = data, size = size, pixels = 1200) else
    geom_point(aes(colour = cls), data = data, size = size, stroke = 0, shape = 16)
  ggplot(x, aes(px, py)) + layer(bg, bg_size) + layer(fg, st_size) +
    scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2.4, shape = 16), nrow = 1)) +
    coord_equal(expand = FALSE) + labs(title = title) + theme_spatial()
}

# h: overview per condition, with the zoom box
p_h <- lapply(seq_len(nrow(rep_fov)), function(i) {
  r <- rep_fov[i]
  x <- d[mouse_id == r$mouse_id]
  b <- x[fov_id == r$fov_id, .(x0 = min(px), x1 = max(px), y0 = min(py), y1 = max(py))]
  map(x, paste0(r$condition, "\n(mouse ", sub(".*__", "", r$mouse_id), ")"), sp$overview_point_size, sp$overview_state_size) +
    annotate("rect", xmin = b$x0, xmax = b$x1, ymin = b$y0, ymax = b$y1, fill = NA, colour = "black", linewidth = 0.35) +
    guides(colour = "none")          # one legend for the figure, from the enlarged FOVs in i
})

# i: enlarged FOVs with a scale bar
sb <- sp$scale_bar_um
p_i <- lapply(seq_len(nrow(rep_fov)), function(i) {
  r <- rep_fov[i]
  x <- d[fov_id == r$fov_id]
  xr <- range(x$px); yr <- range(x$py)
  counts <- paste(sprintf("%s %d", c("qHSC", "aHSC", "hi", "lo"), unlist(r[, ..state_levels])), collapse = " | ")
  map(x, paste0(r$condition, ", FOV ", sub(".*__", "", r$fov_id)), sp$zoom_point_size, sp$zoom_state_size, raster = FALSE) +
    annotate("segment", x = xr[2] - sb - 15, xend = xr[2] - 15, y = yr[1] + 15, yend = yr[1] + 15, linewidth = 0.6) +
    annotate("text", x = xr[2] - sb / 2 - 15, y = yr[1] + 32, label = paste(sb, "µm"), size = 2.1, family = pub_font()) +
    labs(subtitle = counts) + theme(plot.subtitle = element_text(size = 5.5, hjust = 0.5))
})

fig <- (wrap_plots(p_h, nrow = 1) / wrap_plots(p_i, nrow = 1)) +
  plot_layout(guides = "collect", heights = c(1, 1)) +
  plot_annotation(tag_levels = list(c("h", rep("", 3), "i", rep("", 3))),
                  caption = paste0("Cell centroids. Box in h = FOV enlarged in i. Counts in i: qHSC | aHSC | CAF Acta2-high | CAF Acta2-low. ",
                                   if (src == "updated_rna") "Updated_RNA states." else "AtoMx-count check run.")) &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 9))
save_panel(fig, FIG, "FigS_stellate_spatial_h_i", width_mm = 183, height_mm = 130, tiff = FALSE)

# all mice (selection-free): one map per condition with every mouse of that
# condition, as in Fig. 3A-C; each tissue is labelled with its mouse number
lab <- d[, .(px = stats::median(px), py = max(py)), by = .(condition, mouse_id)]
p_all <- lapply(cond_levels, function(cnd) {
  map(d[condition == cnd], cnd, sp$overview_point_size * 0.8, sp$overview_state_size * 0.8) +
    geom_text(data = lab[condition == cnd], aes(px, py, label = paste0("#", sub(".*__", "", mouse_id))),
              vjust = -0.4, size = 2.2, family = pub_font(), inherit.aes = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.06))) + coord_equal()
})
fig_all <- wrap_plots(p_all, ncol = 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_panel(fig_all, FIG, "FigS_stellate_spatial_all_mice", width_mm = 183, height_mm = 200, tiff = FALSE)
save_source_data(d[, .N, by = .(condition, mouse_id, cls)][order(condition, mouse_id, cls)], FIG, "spatial_cell_counts")
message("Done")
