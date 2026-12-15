#!/usr/bin/env Rscript
# Supplementary Figure 6. Hepatic stellate cells as a source of Spp1: one compact figure for
# Reviewer 2, comment 2 ("their relative roles should be addressed").
# Reads stage-16 tables (results/16_stellate_cells/); no statistics here.
#   a  where the cells are: map of one tissue region and one enlarged FOV at
#      the tumor border
#   b  what they are: HSC identity and activation genes in qHSC, aHSC and CAF
#   c  Spp1 per cell, each cell group in its own compartment
#   d  share of all Spp1 transcripts by cell group, metastases and adjacent liver
# Panels a, c and d show one condition (params figures$stellate$compact$condition:
# WT tumor cells in WT hosts). The two CAF states are shown as one group.
# Panels c and d count every transcript assigned to a cell, so for stellate
# cells and CAFs they are upper limits (signal from neighbouring cells included).
#
# Two versions:
#   (default)  the manuscript figure, Supplementary Fig. 6: all cells of a group
#              taken together, no mouse assignment (authors' decision of 4 Dec
#              2026). Reads stage 16 `pooled`. Saved under the name in params
#              figures$stellate$compact$figure_name, as the whole figure and as
#              single panels. Run and checked by run_figS6_stellate.sh.
#   mouse      the mouse-level version (means of mice, one circle per mouse;
#              reads stage 16 `analyze`). Not in the manuscript; kept for studies
#              with identified animals. Saved as FigS_stellate_compact.
# The full mouse-level analysis (abundance, paired genes, distance, host-genotype
# tests) is in figures/figS_stellate.R and figures/figS_stellate_spatial.R.
#
# Usage: Rscript figures/figS6.R [mouse]

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("plotting.R", "plot_descriptive.R", "io.R")) source(file.path(root, "R", f))
args <- commandArgs(trailingOnly = TRUE)
version <- if (length(args)) args[1] else "pooled"
if (!version %in% c("pooled", "mouse")) stop("Argument must be 'mouse' or absent")
pooled <- version == "pooled"
params <- read_params(root); paths <- read_paths(root)
fs <- params$figures$stellate; sp <- fs$spatial; cp <- fs$compact
if (is.null(cp)) stop("config/params.yml has no figures$stellate$compact block")
state_levels <- unname(unlist(params$stellate$state_labels))       # qHSC, aHSC, CAF Acta2-low, CAF Acta2-high
caf_states <- state_levels[3:4]; caf <- cp$caf_label
cond <- cp$condition
grp_cols <- unlist(cp$colours)
min_cells <- params$stellate$min_cells
tab <- function(...) {
  f <- results_path("16_stellate_cells", ..., root = root, paths = paths)
  if (!file.exists(f)) stop("Missing ", f, " - run scripts/16_stellate_cells.R ", if (pooled) "pooled" else "analyze")
  fread(f)
}
FIG <- if (pooled) cp$figure_name else "FigS_stellate_compact"
theme_set(theme_pub())
mouse_no <- function(id) sub(".*__", "", id)
merge_caf <- function(x) fifelse(x %chin% caf_states, caf, x)
big <- function(n) format(n, big.mark = ",", trim = TRUE)

# --- a. Location -------------------------------------------------------------
inp <- results_path("16_stellate_cells", "00_input", "cells_markers_updated_rna.csv.gz", root = root, paths = paths)
if (!file.exists(inp)) stop("No stage-16 per-cell table: run scripts/16_stellate_cells.R extract")
d <- fread_gz(inp, select = c("cell_key", "l2", "subcluster", "niche", "fov_id", "x_mm", "y_mm", if (!pooled) "mouse_id", "condition"))
d <- d[condition == cond]
st <- if (pooled) tab("pooled", "subcluster_states.csv") else tab("states", "subcluster_profiles_and_states.csv")
d[, compartment := fifelse(niche %chin% unlist(params$stellate$liver_niches), "Liver", "Tumor")]
d[, state := NA_character_]
is_mes <- d$l2 == params$stellate$mesenchymal_label
d[is_mes, state := st$state[match(paste(compartment, subcluster), paste(st$compartment, st$subcluster))]]
if (anyNA(d$state[is_mes])) stop("Mesenchymal cells without a state")
bg_cols <- unlist(sp$background_colours)
map_cols <- c(bg_cols, grp_cols[c("qHSC", "aHSC", caf)])
d[, cls := fifelse(is.na(state), fifelse(compartment == "Liver", "Liver-niche cell", "Tumor-niche cell"), merge_caf(state))]
d[, cls := factor(cls, levels = names(map_cols))]
flip <- isTRUE(params$figures$descriptive$flip_xy)
d[, `:=`(px = 1000 * (if (flip) y_mm else x_mm), py = 1000 * (if (flip) x_mm else y_mm))]     # um

if (pooled) {
  # the tissue region (contiguous block of FOVs) and the FOV chosen by stage 16 `pooled`
  mf <- tab("pooled", "map_fovs.csv")[condition == cond & region_shown == TRUE]
  rep_fov_id <- mf[fov_shown == TRUE, fov_id]
  xm <- d[fov_id %chin% mf$fov_id]
  map_title <- sprintf("%s, one tissue region (%d FOVs)", cond, nrow(mf))
  save_source_data(mf[fov_shown == TRUE], FIG, "a_selection")
  save_source_data(xm[, .N, by = cls][order(cls)], FIG, "a_cell_counts")
} else {
  # representative mouse and FOV: the rule of figS_stellate_spatial.R (four states)
  fov <- d[, c(list(n = .N, liver_share = mean(compartment == "Liver")),
               setNames(lapply(state_levels, function(s) sum(state == s, na.rm = TRUE)), state_levels)), by = .(mouse_id, fov_id)]
  lim <- unlist(sp$interface_liver_share)
  fov[, interface := liver_share >= lim[1] & liver_share <= lim[2]]
  fov[, `:=`(min_state = do.call(pmin, .SD), sum_state = Reduce(`+`, .SD)), .SDcols = state_levels]
  mice <- fov[, .(interface_fovs = sum(interface), cells = sum(n)), by = mouse_id]
  rep_mouse <- mice[order(-interface_fovs, -cells)][1]
  rep_fov <- fov[mouse_id == rep_mouse$mouse_id][order(-min_state, -sum_state)][1]
  rep_fov_id <- rep_fov$fov_id
  xm <- d[mouse_id == rep_mouse$mouse_id]
  map_title <- sprintf("%s, mouse %s", cond, mouse_no(rep_mouse$mouse_id))
  save_source_data(cbind(condition = cond, rep_fov, interface_fovs = rep_mouse$interface_fovs), FIG, "a_selection")
  save_source_data(xm[, .N, by = .(mouse_id, cls)][order(cls)], FIG, "a_cell_counts")
}

map <- function(x, bg_size, st_size, raster) {
  bg <- x[as.integer(cls) <= 2]; fg <- x[as.integer(cls) > 2]
  layer <- function(data, size) if (raster) cell_points(aes(colour = cls), data = data, size = size, pixels = 1200) else
    geom_point(aes(colour = cls), data = data, size = size, stroke = 0, shape = 16)
  ggplot(x, aes(px, py)) + layer(bg, bg_size) + layer(fg, st_size) +
    scale_colour_manual(values = map_cols, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2.4, shape = 16), nrow = 1)) +
    coord_equal(expand = FALSE) + theme_spatial()
}
box <- xm[fov_id == rep_fov_id, .(x0 = min(px), x1 = max(px), y0 = min(py), y1 = max(py))]
p_map <- map(xm, sp$overview_point_size, sp$overview_state_size, raster = TRUE) +
  annotate("rect", xmin = box$x0, xmax = box$x1, ymin = box$y0, ymax = box$y1, fill = NA, colour = "black", linewidth = 0.35) +
  labs(title = map_title)
xz <- xm[fov_id == rep_fov_id]; xr <- range(xz$px); yr <- range(xz$py); sb <- sp$scale_bar_um
p_zoom <- map(xz, sp$zoom_point_size, sp$zoom_state_size, raster = FALSE) +
  annotate("segment", x = xr[2] - sb - 15, xend = xr[2] - 15, y = yr[1] + 15, yend = yr[1] + 15, linewidth = 0.6) +
  annotate("text", x = xr[2] - sb / 2 - 15, y = yr[1] + 34, label = paste(sb, "\u00b5m"), size = 2.1, family = pub_font()) +
  labs(title = "Boxed field, enlarged")
p_a <- wrap_elements(full = (p_map + p_zoom + plot_layout(guides = "collect", widths = c(1.25, 1)) &
                               theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))))

# --- b. Identity and activation genes (all four conditions) -----------------
if (pooled) {
  gs <- tab("pooled", "genes_by_state.csv")[gene %in% cp$dot_genes]
  gs[, grp := merge_caf(state)]
  dot <- gs[, .(n_cells = sum(n_cells), level = 1e4 * sum(gene_counts) / sum(total_counts),
                detected = sum(fraction_detected * n_cells) / sum(n_cells)), by = .(grp, gene)]
  nb <- unique(dot[, .(grp, n_cells)])[match(c("qHSC", "aHSC", caf), grp)]
  sub_b <- sprintf("All cells of each group, four genotype groups together (%s)", paste(sprintf("%s %s", nb$grp, big(nb$n_cells)), collapse = "; "))
} else {
  pb <- tab("activation", "pseudobulk_by_mouse_state.csv")[gene %in% cp$dot_genes]
  pb[, grp := merge_caf(state)]
  pb <- pb[, .(n_cells = sum(n_cells), per10k = 1e4 * sum(gene_counts) / sum(total_counts),
               detected = sum(fraction_detected * n_cells) / sum(n_cells)), by = .(mouse_id, grp, gene)][n_cells >= min_cells]
  dot <- pb[, .(level = mean(per10k), detected = mean(detected), n_mice = .N), by = .(grp, gene)]
  sub_b <- sprintf("Mean of mouse-level pseudobulks, all four genotype groups (%s mice)", paste(unique(range(dot$n_mice)), collapse = " to "))
}
dot[, scaled := (level - mean(level)) / stats::sd(level), by = gene]
dot[, `:=`(grp = factor(grp, levels = rev(c("qHSC", "aHSC", caf))), gene = factor(gene, levels = cp$dot_genes))]
p_b <- ggplot(dot, aes(gene, grp)) +
  geom_point(aes(size = detected, colour = scaled)) +
  scale_colour_gradient2(low = "#3B6FB6", mid = "grey92", high = "#B2182B", name = "Level\n(z across groups)") +
  scale_size_area(max_size = 4, name = "Cells with\ntranscript", labels = scales::percent) +
  labs(title = "Identity (left) and activation genes (right)", subtitle = sub_b, x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), legend.key.height = unit(2.6, "mm"))
save_source_data(dot[order(grp, gene)], FIG, "b")

# --- c, d. Spp1 in the chosen condition -------------------------------------
comp_lab <- c(Tumor = "Metastases", Liver = "Adjacent liver")
home <- rbind(data.table(compartment = "Tumor", grp = unlist(cp$tumor_groups)),
              data.table(compartment = "Liver", grp = unlist(cp$liver_groups)))
if (pooled) {
  s1 <- tab("pooled", "spp1_by_condition_compartment_group.csv")[condition == cond]
  s1[, grp := merge_caf(group)]
  s1 <- s1[, .(n_cells = sum(n_cells), total_counts = sum(total_counts), spp1 = sum(gene_counts)), by = .(compartment, grp)]
  s1[, share := spp1 / sum(spp1), by = compartment]
  s1[, per10k := 1e4 * spp1 / total_counts]
  mc <- s1[home, on = .(compartment, grp)][, .(compartment, grp, n_cells, mean = per10k)]
  pc <- NULL
  sub_c <- sprintf("%s, all cells of each group", cond)
  sub_d <- sprintf("%s, all cells", cond)
} else {
  s1 <- tab("spp1", "spp1_by_mouse_compartment_group.csv")[condition == cond]
  s1[, grp := merge_caf(group)]
  s1 <- s1[, .(n_cells = sum(n_cells), total_counts = sum(total_counts), spp1 = sum(gene_counts)), by = .(mouse_id, compartment, grp)]
  s1[, `:=`(per10k = 1e4 * spp1 / total_counts, share = spp1 / sum(spp1)), by = .(mouse_id, compartment)]
  s1[, per10k := 1e4 * spp1 / total_counts]
  n_mice <- uniqueN(s1$mouse_id)
  pc <- s1[home, on = .(compartment, grp)][n_cells >= min_cells]
  mc <- pc[, .(mean = mean(per10k), lo = min(per10k), hi = max(per10k), n_mice = .N), by = .(compartment, grp)]
  sub_c <- sprintf("%s, n = %d mice\nbar = mean; circle = one mouse", cond, n_mice)
  sub_d <- sprintf("%s, n = %d mice\nmean of mice", cond, n_mice)
}

# c. per cell, each group in its own compartment
ord <- mc[order(mean), grp]
for (x in list(pc, mc)) if (!is.null(x)) x[, `:=`(grp = factor(grp, levels = ord), comp = factor(comp_lab[compartment], levels = comp_lab))]
p_c <- ggplot(mc, aes(mean, grp)) +
  geom_col(aes(fill = grp), width = 0.7) +
  (if (!pooled) geom_point(data = pc, aes(per10k, grp), shape = 21, size = 1.3, stroke = 0.3, fill = "white", colour = "grey20")) +
  facet_grid(comp ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = grp_cols, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Spp1 per cell", subtitle = sub_c, x = "Spp1 per 10,000 transcripts", y = NULL) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "bold"))
if (pooled) save_source_data(mc[order(comp, -mean), .(compartment = comp, group = grp, n_cells, per10k = mean)], FIG, "c") else
  save_source_data(pc[order(comp, -per10k), .(mouse_id, compartment = comp, group = grp, n_cells, per10k)], FIG, "c")

# d. share of all Spp1 transcripts
shown <- names(grp_cols)[names(grp_cols) != cp$other_label]
s1[, src := fifelse(grp %chin% shown, grp, cp$other_label)]
if (pooled) {
  md <- s1[, .(share = sum(share)), by = .(compartment, src)]
  md <- md[CJ(compartment = names(comp_lab), src = names(grp_cols)), on = .(compartment, src)]
  md[is.na(share), share := 0]
} else {
  sh <- s1[, .(share = sum(share)), by = .(mouse_id, compartment, src)]
  sh <- sh[CJ(mouse_id = unique(sh$mouse_id), compartment = names(comp_lab), src = names(grp_cols)), on = .(mouse_id, compartment, src)]
  sh[is.na(share), share := 0]
  md <- sh[, .(share = mean(share), lo = min(share), hi = max(share)), by = .(compartment, src)]
  save_source_data(sh[order(compartment, mouse_id, src)], FIG, "d_by_mouse")
}
md[, `:=`(src = factor(src, levels = rev(names(grp_cols))), comp = factor(comp_lab[compartment], levels = rev(comp_lab)))]
setorder(md, comp, -src)
md[, mid := cumsum(share) - share / 2, by = comp]
pct <- function(x) ifelse(x == 0, "–", ifelse(x < 0.0995, sprintf("%.1f%%", 100 * x), sprintf("%.0f%%", 100 * x)))
leg <- sapply(names(grp_cols), function(k) sprintf("%s (%s | %s)", k, pct(md[src == k & compartment == "Tumor", share]),
                                                   pct(md[src == k & compartment == "Liver", share])))
p_d <- ggplot(md, aes(share, comp, fill = src)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.2) +
  geom_text(data = md[share >= 0.08], aes(x = mid, label = pct(share)), size = 2.1, family = pub_font(),
            colour = ifelse(md[share >= 0.08, src] == cp$other_label, "black", "white")) +
  scale_fill_manual(values = grp_cols, breaks = names(grp_cols), labels = leg, name = "Metastases | adjacent liver") +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(title = "Share of all Spp1 transcripts", subtitle = sub_d, x = "Share of Spp1 transcripts in the compartment", y = NULL) +
  theme(legend.key.size = unit(2.6, "mm"))
if (pooled) save_source_data(md[order(comp, src), .(compartment = comp, group = src, share)], FIG, "d") else
  save_source_data(md[order(comp, src), .(compartment = comp, group = src, mean_share = share, min_share = lo, max_share = hi)], FIG, "d")

# --- assemble ----------------------------------------------------------------
design <- "AAAAAAAAAAAA\nBBBBBBBBBBBB\nCCCCCDDDDDDD"
if (pooled) {
  L <- if (identical(cp$panel_tags, "a")) letters else LETTERS
  fig <- p_a + p_b + p_c + p_d + plot_layout(design = design, heights = c(1.45, 0.42, 0.62)) +
    plot_annotation(tag_levels = cp$panel_tags, title = if (nzchar(cp$figure_title)) cp$figure_title,
                    caption = sprintf("%s, %s, %s: %s (WT tumor cells, WT host), all cells. %s: all groups. %s, %s: all transcripts assigned to a cell are counted.",
                                      L[1], L[3], L[4], cond, L[2], L[3], L[4]),
                    theme = theme(plot.title = element_text(face = "bold", size = 10))) &
    theme(plot.tag = element_text(face = "bold", size = 9))
  if (!cell_svg()) message("Package scattermore is not installed: the map is drawn as single points, so its SVG and PDF are large")
  save_panel(fig, FIG, FIG, width_mm = 183, height_mm = 205)
  # single panels (no letters), for assembly outside R
  save_panel(p_a, FIG, paste0(FIG, L[1]), width_mm = 183, height_mm = 116)
  save_panel(p_b, FIG, paste0(FIG, L[2]), width_mm = 183, height_mm = 48)
  save_panel(p_c, FIG, paste0(FIG, L[3]), width_mm = 78, height_mm = 52)
  save_panel(p_d, FIG, paste0(FIG, L[4]), width_mm = 128, height_mm = 52)
  message(sprintf("Done: %s (%s), %s cells in the region, FOV %s", FIG, cond, big(nrow(xm)), rep_fov_id))
} else {
  fig <- p_a + p_b + p_c + p_d + plot_layout(design = design, heights = c(1.45, 0.42, 0.62)) +
    plot_annotation(tag_levels = "a",
                    caption = sprintf("a, c, d: %s (WT tumor cells, WT host; n = %d mice). b: all groups. c, d: all transcripts assigned to a cell are counted.",
                                      cond, n_mice)) &
    theme(plot.tag = element_text(face = "bold", size = 9))
  save_panel(fig, FIG, FIG, width_mm = 183, height_mm = 200, tiff = FALSE, svg = cell_svg())
  message(sprintf("Done: %s, mouse %s, FOV %s", cond, rep_mouse$mouse_id, rep_fov_id))
}
