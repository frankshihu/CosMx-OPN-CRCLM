#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Panels e-g rest on the assumption that the Spp1 signal of host cells in host-KO mice is
# background; knock-out cells can retain detectable Spp1 mRNA, so that assumption is not safe
# (docs/ANALYSIS_NOTES.md, note 2).
# Hepatic stellate cells and Spp1 (mouse-level version of Supplementary Fig. 6; not in the manuscript).
# Reads stage-16 tables (results/16_stellate_cells/); no statistics here.
#   a  marker profile of the four mesenchymal states (mean over mice)
#   b  abundance of each state per mouse (% of compartment cells)
#   c  qHSC -> aHSC -> CAF: selected genes per mouse (lines join one mouse)
#   d  liver HSCs: median distance to the nearest tumor-niche cell per mouse
#   e  Spp1 per mouse in mesenchymal states, tumor cells and macrophages
#   f  host-KO minus host-WT Spp1 at matched neighbourhood Spp1 (tumor niches)
#   g  source of tumor-niche Spp1 transcripts in each host-WT mouse: tumor cells
#      (all transcripts) and each host group's host-intrinsic estimate (stage 16, 6d);
#      the rest of the host-cell signal is shown as neighbour signal
# Spatial maps of the four states: figures/figS_stellate_spatial.R
#
# Usage: Rscript figures/figS_stellate.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "plotting.R"))
params <- read_params(root); paths <- read_paths(root)
fs <- params$figures$stellate
cond_levels <- condition_labels(params)
cols <- unlist(fs$condition_colours)[cond_levels]; shp <- unlist(fs$condition_shapes)[cond_levels]
state_levels <- unname(unlist(params$stellate$state_labels))
state_cols <- unlist(fs$state_colours)
tab <- function(...) fread(results_path("16_stellate_cells", ..., root = root, paths = paths))
FIG <- "FigS_stellate"
src <- readLines(results_path("16_stellate_cells", "counts_source.txt", root = root, paths = paths))
caption_src <- if (src == "updated_rna") "Updated_RNA counts" else "AtoMx counts (check run; final figure from Updated_RNA)"
theme_set(theme_pub())
pos <- position_jitter(width = 0.15, height = 0, seed = 1)

# a. Marker profile (dot plot): colour = mean per-10k level over mice, scaled
#    per gene; size = mean fraction of cells with >= 1 transcript.
pb <- tab("activation", "pseudobulk_by_mouse_state.csv")
pb <- pb[n_cells >= params$stellate$min_cells & gene %in% fs$dot_genes]
dot <- pb[, .(level = mean(per10k), detected = mean(fraction_detected), n_mice = .N), by = .(state, gene)]
dot[, scaled := (level - mean(level)) / stats::sd(level), by = gene]
dot[, `:=`(state = factor(state, levels = rev(state_levels)), gene = factor(gene, levels = fs$dot_genes))]
p_a <- ggplot(dot, aes(gene, state)) +
  geom_point(aes(size = detected, colour = scaled)) +
  scale_colour_gradient2(low = "#3B6FB6", mid = "grey92", high = "#B2182B", name = "Level\n(z across states)") +
  scale_size_area(max_size = 3.5, name = "Fraction of cells\ndetected", labels = scales::percent) +
  labs(title = "Mesenchymal states: HSC identity and activation genes", x = NULL, y = NULL,
       subtitle = "Mean of mouse-level pseudobulks (transcripts per 10,000)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))
save_source_data(dot, FIG, "a")

# b. Abundance per mouse
ab <- tab("abundance", "state_counts_by_mouse.csv")
ab[, `:=`(state = factor(state, levels = state_levels), condition = factor(condition, levels = cond_levels))]
p_b <- ggplot(ab, aes(state, pct_of_compartment, colour = condition, shape = condition)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.7, seed = 1), size = 1.3) +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) +
  labs(title = "Present in every mouse", subtitle = "HSC: % of liver-niche cells\nCAF: % of tumor-niche cells",
       x = NULL, y = "% of compartment cells", colour = NULL, shape = NULL) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_source_data(ab, FIG, "b")

# c. Selected genes per mouse across states (lines join a mouse)
pc <- tab("activation", "pseudobulk_by_mouse_state.csv")[n_cells >= params$stellate$min_cells & gene %in% fs$paired_genes]
pc[, `:=`(state = factor(state, levels = state_levels), gene = factor(gene, levels = fs$paired_genes),
          condition = factor(condition, levels = cond_levels))]
p_c <- ggplot(pc, aes(state, per10k + 1)) +
  geom_line(aes(group = mouse_id), colour = "grey75", linewidth = 0.25) +
  geom_point(aes(colour = condition, shape = condition), size = 1) +
  facet_wrap(~gene, nrow = 1, scales = "free_y") + scale_y_log10() +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) +
  labs(title = "Loss of quiescence genes and gain of activation genes", x = NULL,
       y = "Transcripts per 10,000 + 1", colour = NULL, shape = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text = element_text(face = "bold.italic"))
save_source_data(pc, FIG, "c")

# d. Distance of liver HSCs to the tumor
dd <- tab("spatial", "liver_hsc_distance_to_tumor_by_mouse.csv")[n_with_tumor_in_fov >= params$stellate$min_cells]
dt <- tab("spatial", "liver_hsc_distance_test.csv")
dd[, `:=`(state = factor(state, levels = state_levels[1:2]), condition = factor(condition, levels = cond_levels))]
paired <- dd[, if (.N == 2) .SD, by = mouse_id]
p_d <- ggplot(paired, aes(state, median_dist_um)) +
  geom_line(aes(group = mouse_id), colour = "grey70", linewidth = 0.3) +
  geom_point(aes(colour = condition, shape = condition), size = 1.4) +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) +
  labs(title = "aHSCs border the tumor",
       subtitle = sprintf("%d/%d mice closer; Wilcoxon p = %s", dt$n_mice_A_closer, dt$n_mice, format_q(dt$p_wilcoxon)),
       x = NULL, y = "Median distance to nearest\ntumor-niche cell (\u00b5m)", colour = NULL, shape = NULL)
save_source_data(paired, FIG, "d")

# e. Spp1 per mouse
sp <- tab("spp1", "spp1_by_mouse_compartment_group.csv")
groups_e <- c(state_levels, "Tumor cells", "Macrophages")
sp <- sp[group %in% groups_e & n_cells >= params$stellate$min_cells &
           ((compartment == "Liver" & group %in% c(state_levels[1:2], "Macrophages")) |
              (compartment == "Tumor" & group %in% c(state_levels[3:4], "Tumor cells", "Macrophages")))]
sp[, `:=`(group = factor(group, levels = groups_e), condition = factor(condition, levels = cond_levels),
          compartment = factor(compartment, levels = c("Liver", "Tumor"), labels = c("Liver", "Tumor")))]
p_e <- ggplot(sp, aes(group, per10k, colour = condition, shape = condition)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75, seed = 1), size = 1.1) +
  facet_grid(~compartment, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) +
  labs(title = "Spp1 transcripts", subtitle = "Assumption (not safe, see header): in host-KO mice, host-cell signal = spill-over",
       x = NULL, y = "Spp1 per 10,000 transcripts", colour = NULL, shape = NULL) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_source_data(sp, FIG, "e")

# f. Host difference at matched neighbourhood Spp1 (tumor niches)
nb <- tab("spp1", "spp1_by_neighbourhood_host_tests.csv")[compartment == "Tumor" & is.finite(hostKO_minus_WT)]
nb_groups <- c("CAF Acta2-high", "CAF Acta2-low", "Macrophages", "Tumor cells")
nb <- nb[group %in% nb_groups]
bin_levels <- unique(nb$nbr_bin[order(as.numeric(sub("^\\[([0-9.]+),.*", "\\1", nb$nbr_bin)))])
nb[, `:=`(group = factor(group, levels = nb_groups), nbr_bin = factor(nbr_bin, levels = bin_levels),
          label = ifelse(p_exact < 0.05, "*", ""))]
p_f <- ggplot(nb, aes(nbr_bin, hostKO_minus_WT, fill = group)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = label, y = hostKO_minus_WT - 1.5), position = position_dodge(0.8), size = 3, vjust = 1) +
  scale_fill_manual(values = state_cols[nb_groups]) +
  labs(title = "Estimated host-intrinsic Spp1 (matched neighbourhood; rests on the same assumption)",
       subtitle = "Tumor niches; tumor cells = negative control\n* exact stratified permutation p < 0.05",
       x = "Neighbourhood Spp1 (cells within 20 \u00b5m; per 10,000)", y = "Spp1 per 10,000\n(host KO - WT)", fill = NULL)
save_source_data(nb, FIG, "f")

# g. Source of tumor-niche Spp1 in host-WT mice (only there is a host-KO reference)
ie <- tab("spp1", "spp1_intrinsic_estimate_by_mouse.csv")[compartment == "Tumor" & host_spp1 == "WT"]
shown <- unlist(fs$source_groups_g)
ie[, src := fifelse(group == "Tumor cells" | group %in% shown, group, "Other host cells")]
own <- ie[, .(transcripts = sum(fifelse(group == "Tumor cells", spp1_transcripts, intrinsic_estimate))), by = .(mouse_id, condition, src)]
nbr <- ie[group != "Tumor cells", .(transcripts = sum(spp1_transcripts - intrinsic_estimate)), by = .(mouse_id, condition)]
nbr[, src := "Host cells: neighbour signal"]
g <- rbind(own, nbr, use.names = TRUE)
g[, share := transcripts / sum(transcripts), by = mouse_id]
src_cols <- unlist(fs$source_colours_g)
g_cond <- intersect(cond_levels, unique(g$condition))
means <- g[, .(m = mean(share)), by = .(src, condition)]
lab <- sapply(names(src_cols), function(k) paste0(k, " (", paste(sprintf("%.1f%%", 100 * means[src == k][match(g_cond, condition), m]), collapse = " / "), ")"))
g[, `:=`(src = factor(src, levels = rev(names(src_cols))), condition = factor(condition, levels = g_cond),
         mouse = sub(".*__", "", mouse_id))]
p_g <- ggplot(g, aes(mouse, share, fill = src)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.15) +
  facet_grid(~condition, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = src_cols, labels = lab, breaks = names(src_cols), name = paste0("Mean share (", paste(g_cond, collapse = " / "), ")")) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(title = "Source of Spp1 transcripts in metastases (host estimates rest on the same assumption)",
       subtitle = "Tumor niches, WT hosts; host groups: host-intrinsic estimate (KOt: tumor transcripts are the non-functional KO allele)",
       x = "Mouse", y = "Share of Spp1 transcripts") +
  theme(legend.position = "right", legend.key.size = unit(2.6, "mm"))
save_source_data(g[order(condition, mouse_id, src)], FIG, "g")

design <- "AAAA\nBBDD\nCCCC\nEEFF\nGGGG"
fig <- p_a + p_b + p_c + p_d + p_e + p_f + p_g + plot_layout(design = design, heights = c(1, 1, 0.9, 1.1, 0.8)) +
  plot_annotation(tag_levels = "a", caption = paste(sprintf("Mouse = unit (n = %d).", data.table::uniqueN(data.table::fread(design_file("fov_map.csv", root))$mouse_id)), caption_src)) &
  theme(plot.tag = element_text(face = "bold", size = 9))
save_panel(fig, FIG, "FigS_stellate_full", width_mm = 183, height_mm = 290, tiff = FALSE)
for (nm in c("a", "b", "c", "d", "e", "f", "g")) {
  p <- get(paste0("p_", nm))
  w <- switch(nm, a = 183, c = 183, g = 150, 90); h <- switch(nm, a = 60, c = 55, 60)
  save_panel(p, FIG, paste0("FigS_stellate_", nm), width_mm = w, height_mm = h, tiff = FALSE)
}
message("Done")
