#!/usr/bin/env Rscript
# Figure 5 (CosMx part). Figure scripts do no statistics.
#
# Panels of the R1 figure and the panel names of this script:
#   5A      A              myeloid cell types in the tumor nodules (donuts)
#   5B      B              marker genes of the three myeloid cell types
#   5C      CD             UMAP by cell type (file Fig5C)
#   5D      R1             pseudotime on the UMAP, two-endpoint fit (file Fig5D_R1;
#                          CD also writes Fig5D, the fit of the submission)
#   5E-G    R1_one_axis    violins, Cxcl10 trend and bin shares on the single
#                          monocyte-to-macrophage axis of that fit
#   Rscript figures/fig5.R                            # panels A-G (the default)
#   Rscript figures/fig5.R A B CD R1 R1_one_axis      # the same, named
#   Rscript figures/fig5.R slingshot                  # all Slingshot panels + stage-13 diagnostics
# Panel H of the R1 figure (scVI) is not drawn by this pipeline.
#
# Slingshot panels:
#   5A  donuts of monocytes / M1 / M2 within tumor nodules, by condition
#       (stage 07 corrected tumor-nodule table)
#   A_mouse: the same shares with one dot per mouse (file Fig5A_by_mouse). Not
#       in the manuscript; kept for studies with identified animals.
#   5B  dot plot of the myeloid marker genes (stage 13 reproduce)
#   5C  UMAP by cell type;  5D  Slingshot pseudotime on the UMAP (+ curve)
#   5E  pseudotime violins by cell type
#   5F  Cxcl10 GAM trend along pseudotime
#   5G  legacy: share of each bin's cells by condition (pooled cells);
#       5G_by_mouse: each mouse's own distribution over the same bins
#   5_diagnostics: what drives 5D (stage 13 diagnose), for the authors
#   5D-G_R1: Slingshot with monocyte root and M1-like/M2-like endpoints
#   5E-G_R1_one_axis (panel name R1_one_axis): the same two-endpoint fit on its
#       single monocyte-to-macrophage axis (the value that colours 5D_R1), with
#       the geoms and colours of the submitted E-G (Rscripts/New Pseudotime.R):
#       violins by cell type, one Cxcl10 trend, and the share of each bin's
#       cells by condition, cells pooled. Uses no mouse assignment. The three
#       panels are drawn at final size for one row of Fig. 5 (to be placed at
#       100%): narrow, legends above or left out, plotting areas of the same
#       height and position (params figures$fig5_one_axis). Also saved side by
#       side as Fig5EFG_R1_one_axis_row.
#       Needs scripts/13_myeloid_trajectory.R one_axis (run_fig5_efg.sh).
#   R1_one_axis_mouse: panel G of that fit at mouse level (one line per mouse,
#       one dot per mouse). Not in the manuscript; kept for studies with
#       identified animals.
# Panels whose stage-13 outputs do not exist yet are skipped with a message.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)

source(file.path(root, "R", "plotting.R"))
source(file.path(root, "R", "io.R"))
params <- read_params(root)
paths <- read_paths(root)
cond_levels <- condition_labels(params)
mcfg <- params$myeloid
myeloid_types <- unlist(mcfg$labels)
pal <- load_palettes(paths)
col_types <- pal$color.l2[myeloid_types]
col_cond <- pal$color.sample
if (is.null(names(col_cond))) names(col_cond) <- cond_levels[seq_along(col_cond)]   # saved without names, in design order
r13 <- function(...) {
  f <- results_path("13_myeloid_trajectory", ..., root = root, paths = paths)
  if (!file.exists(f)) stop("Missing ", f, " - run scripts/13_myeloid_trajectory.R first")
  f
}
cells_cache <- NULL
cells <- function() {
  if (is.null(cells_cache)) {
    cells_cache <<- fread_gz(r13("reproduce", "cells.csv.gz"))
    cells_cache[, celltype := factor(celltype, levels = myeloid_types)]
    cells_cache[, condition := factor(condition, levels = cond_levels)]
  }
  cells_cache
}
umap_theme <- theme_pub() + theme(aspect.ratio = 1)

panel_A <- function() {
  f <- results_path("07_descriptive", "proportions", params$descriptive$tumor_nodules$figures_use,
                    "Tumor_nodules_only_celltype.l2_percent_by_SampleID.csv", root = root, paths = paths)
  d <- fread(f)[`Cell type` %chin% myeloid_types]
  setnames(d, c("Sample ID", "Cell type", "Percent"), c("condition", "celltype", "fraction_of_tumor_nodule_cells"))
  d[, fraction := fraction_of_tumor_nodule_cells / sum(fraction_of_tumor_nodule_cells), by = condition]
  d[, `:=`(condition = factor(condition, levels = cond_levels), celltype = factor(celltype, levels = myeloid_types))]
  save_source_data(d, "Fig5", "Fig5A")
  p <- ggplot(d, aes(x = 2, y = fraction, fill = celltype)) +
    geom_col(width = 1, colour = "white", linewidth = 0.3) + coord_polar(theta = "y") + xlim(0.5, 2.5) +
    facet_wrap(~ condition, nrow = 1) + scale_fill_manual(values = col_types, name = NULL) +
    theme_void(base_size = 7) + theme(strip.text = element_text(face = "bold"), legend.key.size = unit(3, "mm"))
  save_panel(p, "Fig5", "Fig5A", 120, 40, root = root, paths = paths)
}

# Panel A at mouse level (not in the manuscript).
panel_A_mouse <- function() {
  f <- results_path("07_descriptive", "per_mouse", "tumor_nodules_celltype.l2_fraction_by_mouse.csv", root = root, paths = paths)
  if (!file.exists(f)) stop("Missing ", f, " - run scripts/07_descriptive.R proportions with a mouse assignment")
  pm <- fread(f)
  pm <- pm[celltype.l2 %chin% myeloid_types]
  pm[, fraction_of_myeloid := n_cells / sum(n_cells), by = mouse_id]
  pm[, `:=`(condition = factor(condition, levels = cond_levels), celltype = factor(celltype.l2, levels = myeloid_types))]
  save_source_data(pm[, .(condition, mouse_id, celltype, n_cells, fraction_of_myeloid)], "Fig5", "Fig5A_by_mouse")
  q <- ggplot(pm, aes(condition, fraction_of_myeloid, colour = condition)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
    geom_point(size = 1.2, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    facet_wrap(~ celltype, nrow = 1) + scale_colour_manual(values = col_cond, guide = "none") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(x = NULL, y = "Share of tumor-nodule myeloid cells\n(one dot per mouse; bar = mean)") +
    theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_panel(q, "Fig5", "Fig5A_by_mouse", 120, 60, root = root, paths = paths)
}

panel_B <- function() {
  d <- fread(r13("reproduce", "fig5B_dotplot_data.csv"))
  gm <- fread(r13("reproduce", "gene_name_map.csv"))
  order <- gm[match(unlist(mcfg$fig5b_genes), requested)][!is.na(feature), feature]
  d[, `:=`(gene = factor(features.plot, levels = order), celltype = factor(id, levels = rev(c("Monocytes", "M2 like Macrophages", "M1 like Macrophages"))))]
  d <- d[!is.na(gene)]
  save_source_data(d, "Fig5", "Fig5B")
  p <- ggplot(d, aes(gene, celltype)) + geom_point(aes(size = pct.exp, colour = avg.exp.scaled)) +
    scale_colour_gradient2(low = "#e0e0f0", mid = "#4b50b5", high = "#e8113a", midpoint = 0, name = "Average\nexpression") +
    scale_size_area(max_size = 4, name = "Percent\nexpressed") + labs(x = NULL, y = NULL) +
    theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_panel(p, "Fig5", "Fig5B", 120, 45, root = root, paths = paths)
}

panel_CD <- function() {
  x <- cells()
  set.seed(1); x <- x[sample(.N)]                  # random draw order: no cell type painted on top
  save_source_data(x[, .(cell_id, mouse_id, condition, celltype, UMAP_1, UMAP_2, pseudotime_legacy)], "Fig5", "Fig5CD")
  c_ <- ggplot(x, aes(UMAP_1, UMAP_2, colour = celltype)) + geom_point(size = 0.2, stroke = 0) +
    scale_colour_manual(values = col_types, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 2))) +
    labs(x = "UMAP_1", y = "UMAP_2") + umap_theme
  save_panel(c_, "Fig5", "Fig5C", 80, 65, root = root, paths = paths)
  cv <- fread(r13("reproduce", "curves_umap.csv"))
  d_ <- ggplot(x, aes(UMAP_1, UMAP_2, colour = pseudotime_legacy)) + geom_point(size = 0.2, stroke = 0) +
    geom_path(data = cv, aes(UMAP_1, UMAP_2, group = lineage), inherit.aes = FALSE, linewidth = 0.5, colour = "black") +
    scale_colour_viridis_c(option = "plasma", name = "Pseudotime", na.value = "grey80") +
    labs(x = "UMAP_1", y = "UMAP_2") + umap_theme
  save_panel(d_, "Fig5", "Fig5D", 80, 65, root = root, paths = paths)
}

panel_E <- function() {
  x <- cells()[!is.na(pseudotime_legacy)]
  p <- ggplot(x, aes(celltype, pseudotime_legacy, fill = celltype)) +
    geom_violin(scale = "width", alpha = 0.8, linewidth = 0.2) +
    scale_fill_manual(values = col_types, guide = "none") + labs(x = NULL, y = "Pseudotime") +
    theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_panel(p, "Fig5", "Fig5E", 70, 60, root = root, paths = paths)
}

panel_F <- function() {
  tr <- fread(r13("reproduce", "fig5F_gene_trend_gam.csv"))
  save_source_data(tr, "Fig5", "Fig5F")
  p <- ggplot(tr, aes(pseudotime, fit)) + geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey80") +
    geom_line(colour = "#3a8fd9", linewidth = 0.6) + facet_wrap(~ gene, scales = "free_y") +
    labs(x = "Pseudotime", y = "Expression (log-normalized)") + theme_pub()
  save_panel(p, "Fig5", "Fig5F", 70, 55, root = root, paths = paths)
}

panel_G <- function() {
  g <- fread(r13("reproduce", "fig5G_legacy_bin_composition.csv"))
  g[, sample := factor(sample, levels = cond_levels)]
  save_source_data(g, "Fig5", "Fig5G")
  p <- ggplot(g, aes(bin_index, prop, colour = sample)) + geom_line(linewidth = 0.6) +
    labs(x = "Pseudotime (bin)", y = "Fraction of cells", colour = NULL,
         title = "As submitted: share of each bin's cells by condition (cells pooled)") + theme_pub()
  save_panel(p, "Fig5", "Fig5G", 90, 55, root = root, paths = paths)

  m <- fread(r13("mouse", "pseudotime_bins_within_mouse.csv"))
  mm <- fread(r13("mouse", "pseudotime_bins_condition_mean_of_mice.csv"))
  m[, condition := factor(condition, levels = cond_levels)]; mm[, condition := factor(condition, levels = cond_levels)]
  save_source_data(m, "Fig5", "Fig5G_by_mouse")
  q <- ggplot(m, aes(bin_index, fraction)) +
    geom_line(aes(group = mouse_id, colour = condition), linewidth = 0.3, alpha = 0.6) +
    geom_line(data = mm, aes(bin_index, mean_fraction), linewidth = 0.8, colour = "black") +
    facet_wrap(~ condition, nrow = 1) + scale_colour_manual(values = col_cond, guide = "none") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Pseudotime (bin)", y = "Share of the mouse's myeloid cells",
         title = "Each mouse's distribution over the same bins (thin: mice; black: mean of mice)") + theme_pub()
  save_panel(q, "Fig5", "Fig5G_by_mouse", 150, 55, root = root, paths = paths)
}

panel_diag <- function() {
  x <- cells()
  set.seed(1); x <- x[sample(.N)]
  x[, curve_distance := sqrt(get(paste0("curve_dist2_", mcfg$legacy$lineage_used)))]
  a <- ggplot(x, aes(UMAP_1, UMAP_2, colour = curve_distance)) + geom_point(size = 0.2, stroke = 0) +
    scale_colour_viridis_c(option = "magma", direction = -1, name = "Distance\nto curve", trans = "sqrt") +
    labs(title = "a  Distance of each cell to the curve it is projected on") + umap_theme
  b <- ggplot(x, aes(UMAP_1, UMAP_2, colour = celltype)) + geom_point(size = 0.2, stroke = 0) +
    facet_wrap(~ celltype, nrow = 1, labeller = label_wrap_gen(12)) + scale_colour_manual(values = col_types, guide = "none") +
    labs(title = "b  Where each label sits on the UMAP") + umap_theme
  ord <- fread(r13("diagnose", "variant_celltype_order.csv"))[pseudotime == "weighted average over lineages"]
  ord[, `:=`(celltype = factor(celltype, levels = myeloid_types), variant = factor(variant, levels = rev(names(mcfg$diagnostics$variants))))]
  ord[, scaled_median := median / max(q75, na.rm = TRUE), by = variant]
  ord[, `:=`(scaled_q25 = q25 / max(q75, na.rm = TRUE), scaled_q75 = q75 / max(q75, na.rm = TRUE)), by = variant]
  c_ <- ggplot(ord, aes(scaled_median, variant, colour = celltype)) +
    geom_pointrange(aes(xmin = scaled_q25, xmax = scaled_q75), size = 0.2, linewidth = 0.4, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = col_types, name = NULL) +
    labs(x = "Pseudotime (median, IQR; scaled to each fit)", y = NULL, title = "c  Cell-type order under each Slingshot variant") + theme_pub()
  sep <- fread(r13("diagnose", "label_separation_by_embedding.csv"))
  sep[, `:=`(embedding = paste0(reduction, " (", dims, " d)"), label = factor(label, levels = myeloid_types))]
  d_ <- ggplot(sep, aes(embedding, mean_same_label_fraction, fill = label)) + geom_col(position = position_dodge(0.8), width = 0.7) +
    geom_hline(yintercept = 1, linewidth = 0.2, linetype = 2) + scale_fill_manual(values = col_types, name = NULL) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(x = NULL, y = "Neighbours with the same label", title = sprintf("d  Label separation (k = %d nearest neighbours)", mcfg$diagnostics$knn_k)) +
    theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  p <- (a | b) / (c_ | d_) + plot_layout(heights = c(1, 1))
  save_panel(p, "Fig5", "Fig5_diagnostics", 240, 170, root = root, paths = paths)
}


panel_R1 <- function() {
  x <- fread_gz(r13("revised", "cells.csv.gz"))
  lin <- fread(r13("revised", "lineages.csv"))
  x[, `:=`(celltype = factor(celltype, levels = myeloid_types), condition = factor(condition, levels = cond_levels))]
  set.seed(1); x <- x[sample(.N)]
  long <- rbindlist(lapply(seq_len(nrow(lin)), function(i) {
    l <- lin$lineage[i]
    x[branch == lin$branch[i] & !is.na(get(paste0("pseudotime_", l))), .(cell_id, mouse_id, condition, celltype, UMAP_1, UMAP_2,
                                        branch = lin$branch[i], pseudotime = get(paste0("pseudotime_", l)))]
  }))
  save_source_data(long, "Fig5", "Fig5D-E_R1")
  d <- ggplot(x, aes(UMAP_1, UMAP_2, colour = pseudotime)) + geom_point(size = 0.2, stroke = 0) +
    scale_colour_viridis_c(option = "plasma", name = "Pseudotime", na.value = "grey80") +
    labs(x = "UMAP_1", y = "UMAP_2", title = "Monocyte root; M1-like and M2-like endpoints") + umap_theme
  save_panel(d, "Fig5", "Fig5D_R1", 90, 70, root = root, paths = paths)
  e <- ggplot(long, aes(celltype, pseudotime, fill = celltype)) + geom_violin(scale = "width", linewidth = 0.2, alpha = 0.8) +
    facet_wrap(~ branch) + scale_fill_manual(values = col_types, guide = "none") + labs(x = NULL, y = "Pseudotime") +
    theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_panel(e, "Fig5", "Fig5E_R1", 110, 60, root = root, paths = paths)
  tr <- fread(r13("revised", "gene_trend_by_branch.csv"))
  save_source_data(tr, "Fig5", "Fig5F_R1")
  f <- ggplot(tr, aes(pseudotime, fit, colour = branch, fill = branch)) + geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.6) + facet_wrap(~ gene, scales = "free_y") +
    scale_colour_manual(values = setNames(col_types[sub("^to ", "", unique(tr$branch))], unique(tr$branch)), name = NULL, aesthetics = c("colour", "fill")) +
    labs(x = "Pseudotime", y = "Expression (log-normalized)") + theme_pub()
  save_panel(f, "Fig5", "Fig5F_R1", 90, 55, root = root, paths = paths)
  m <- fread(r13("revised", "pseudotime_bins_within_mouse.csv")); mm <- fread(r13("revised", "pseudotime_bins_condition_mean_of_mice.csv"))
  m[, condition := factor(condition, levels = cond_levels)]; mm[, condition := factor(condition, levels = cond_levels)]
  save_source_data(m, "Fig5", "Fig5G_R1")
  g <- ggplot(m, aes(bin_index, fraction)) + geom_line(aes(group = mouse_id, colour = condition), linewidth = 0.3, alpha = 0.6) +
    geom_line(data = mm, aes(bin_index, mean_fraction), linewidth = 0.8) + facet_wrap(~ condition, nrow = 1) +
    scale_colour_manual(values = col_cond, guide = "none") + scale_y_continuous(labels = scales::percent) +
    labs(x = "Pseudotime (bin; monocyte to macrophage)", y = "Share of the mouse's myeloid cells") + theme_pub()
  save_panel(g, "Fig5", "Fig5G_R1", 150, 55, root = root, paths = paths)
  ms <- fread(r13("revised", "mouse_summary.csv")); ms[, condition := factor(condition, levels = cond_levels)]
  save_source_data(ms, "Fig5", "Fig5G_R1_mouse_summary")
  h <- ggplot(ms, aes(condition, fraction_early, colour = condition)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
    geom_point(size = 1.4, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    scale_colour_manual(values = col_cond, guide = "none") + scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = "Myeloid cells in early pseudotime\n(one dot per mouse)") + theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_panel(h, "Fig5", "Fig5G_R1_early_by_mouse", 60, 60, root = root, paths = paths)
}

# Two-endpoint fit on one axis: panels E-G with the geoms and colours of the
# submitted panels (Rscripts/New Pseudotime.R: theme_classic, violins scaled to
# equal width, the GAM trend with its band, default ggplot colours for the
# conditions in G), drawn at final size for one row of Fig. 5. Sizes, text
# size, titles and axis names: params figures$fig5_one_axis.
panel_R1_one_axis <- function() {
  st <- params$figures$fig5_one_axis
  bs <- st$base_size; lw <- st$line_mm; lab <- st$labels
  th <- theme_classic(base_size = bs, base_family = pub_font()) +
    theme(plot.title = element_text(size = bs, hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          plot.margin = margin(0.5, 1.5, 0.5, 0.5, "mm"), axis.ticks.length = unit(0.8, "mm"),
          axis.title.y = element_text(lineheight = 0.9))
  ttl <- function(k) if (nzchar(st$titles[[k]])) ggtitle(st$titles[[k]])

  x <- fread_gz(r13("revised", "cells.csv.gz"), select = c("cell_id", "celltype", "pseudotime"))[!is.na(pseudotime)]
  x[, cluster := factor(celltype, levels = myeloid_types)]
  type_labels <- stats::setNames(myeloid_types, myeloid_types)
  type_labels[names(st$celltype_labels)] <- unlist(st$celltype_labels)
  save_source_data(fread(r13("revised", "one_axis_pseudotime_by_celltype.csv")), "Fig5", "Fig5E_R1_one_axis")
  e <- ggplot(x, aes(cluster, pseudotime, fill = cluster)) + geom_violin(scale = "width", alpha = 0.7, linewidth = lw$violin) +
    scale_fill_manual(values = col_types, drop = TRUE, guide = "none") + scale_x_discrete(labels = type_labels) +
    labs(x = NULL, y = lab$E_y) + th + ttl("E") +
    theme(axis.text.x = if (st$E_label_angle == 0) element_text(lineheight = 0.85) else
      element_text(angle = st$E_label_angle, hjust = 1, vjust = 1, lineheight = 0.85))

  tr <- fread(r13("revised", "one_axis_gene_trend.csv"))
  save_source_data(tr, "Fig5", "Fig5F_R1_one_axis")
  f <- ggplot(tr, aes(pseudotime, fit, colour = gene)) +                 # the saved fit, drawn as geom_smooth() draws it
    geom_smooth(aes(ymin = lower, ymax = upper), stat = "identity", linewidth = lw$trend) +
    scale_colour_manual(values = unlist(st$trend_colours), guide = "none") + labs(x = lab$F_x, y = lab$F_y) + th + ttl("F")

  g <- fread(r13("revised", "one_axis_bin_composition_pooled.csv"))
  g[, sample := factor(sample, levels = cond_levels)]
  g[, drawn := n_bin >= st$min_cells_per_bin]
  save_source_data(g, "Fig5", "Fig5G_R1_one_axis_pooled")
  p <- ggplot(g[drawn == TRUE], aes(bin_index, prop, colour = sample)) + geom_line(linewidth = lw$bins) +
    labs(x = lab$G_x, y = lab$G_y, colour = NULL) + guides(colour = guide_legend(nrow = 2, byrow = TRUE)) + th + ttl("G") +
    theme(legend.position = "top", legend.justification = "center", legend.text = element_text(size = bs * 0.8),
          legend.key.width = unit(3, "mm"), legend.key.height = unit(2, "mm"), legend.spacing.x = unit(0.8, "mm"),
          legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(0.5, "mm"))

  # one row at final size: own widths, common height, plotting areas aligned
  rp <- row_panels(list(E = e, F = f, G = p), st$widths_mm, st$panel_height_mm, st$gap_mm)
  files <- c(E = "Fig5E_R1_one_axis", F = "Fig5F_R1_one_axis", G = "Fig5G_R1_one_axis_pooled")
  for (k in names(files)) save_panel(rp$panels[[k]], "Fig5", files[[k]], rp$widths_mm[[k]], rp$height_mm, root = root, paths = paths)
  save_panel(rp$row, "Fig5", "Fig5EFG_R1_one_axis_row", rp$row_width_mm, rp$height_mm, root = root, paths = paths)
  message(sprintf("Fig. 5E-G at final size: E %g, F %g, G %g mm wide, all %.1f mm high; row %g x %.1f mm",
                  rp$widths_mm[["E"]], rp$widths_mm[["F"]], rp$widths_mm[["G"]], rp$height_mm, rp$row_width_mm, rp$height_mm))
}

# Panel G of the same fit at mouse level (not in the manuscript).
panel_R1_one_axis_mouse <- function() {
  # each mouse's own distribution over the bins, one plot
  m <- fread(r13("revised", "pseudotime_bins_within_mouse.csv")); mm <- fread(r13("revised", "pseudotime_bins_condition_mean_of_mice.csv"))
  m[, condition := factor(condition, levels = cond_levels)]; mm[, condition := factor(condition, levels = cond_levels)]
  save_source_data(m, "Fig5", "Fig5G_R1_one_axis_by_mouse")
  p2 <- ggplot(mm, aes(bin_index, mean_fraction, colour = condition)) +
    geom_line(data = m, aes(bin_index, fraction, group = mouse_id), linewidth = 0.2, alpha = 0.35) +
    geom_line(linewidth = 0.7) + scale_y_continuous(labels = scales::percent) +
    labs(x = "Pseudotime (bin)", y = "Share of the mouse's myeloid cells", colour = NULL) + theme_pub()
  save_panel(p2, "Fig5", "Fig5G_R1_one_axis_by_mouse", 90, 55, root = root, paths = paths)

  # one value per mouse (cells in early pseudotime; cut-off in revised/settings.csv)
  ms <- fread(r13("revised", "mouse_summary.csv")); ms[, condition := factor(condition, levels = cond_levels)]
  save_source_data(ms, "Fig5", "Fig5G_R1_one_axis_early")
  p3 <- ggplot(ms, aes(condition, fraction_early, colour = condition)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
    geom_point(size = 1.4, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, NA)) + guides(colour = "none") +
    labs(x = NULL, y = "Myeloid cells in early pseudotime\n(one dot per mouse)") + theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_panel(p3, "Fig5", "Fig5G_R1_one_axis_early", 55, 58, root = root, paths = paths)
}

panels <- list(A = panel_A, A_mouse = panel_A_mouse, B = panel_B, CD = panel_CD, E = panel_E, F = panel_F, G = panel_G, diagnostics = panel_diag, R1 = panel_R1,
               R1_one_axis = panel_R1_one_axis, R1_one_axis_mouse = panel_R1_one_axis_mouse)
args <- commandArgs(trailingOnly = TRUE)
manuscript <- c("A", "B", "CD", "R1", "R1_one_axis")                # panels A-G of the R1 figure
todo <- if (!length(args)) manuscript else if (identical(args, "slingshot")) names(panels) else args
if (length(bad <- setdiff(todo, names(panels)))) stop("Unknown panel(s): ", paste(bad, collapse = ", "))
for (k in todo) {
  ok <- tryCatch({ panels[[k]](); TRUE }, error = function(e) {
    if (grepl("^Missing ", conditionMessage(e))) { message("Fig. 5 panel ", k, " skipped: ", conditionMessage(e)); FALSE } else stop(e)
  })
  if (ok) message("Fig. 5 panel ", k, " written")
}
