#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Supplementary figure "niches": the tumor niches and their reproducibility
# across mice (Reviewer 3, minor point 2).
#   a  one field of view per niche T1-T8, cells at their centroids coloured by
#      niche. The fields are the manuscript's representative fields, the same
#      ones CellChat is run on (params.yml cellchat$representative; stage 10
#      manifest gives the share of the field's cells assigned to the niche).
#   b  how much of each mouse is each niche: percent of the mouse's cells, one
#      column per mouse (stage 08), with the number of fields imaged under
#      each mouse; at the right, q of the three terms of the mouse-level
#      2 x 2 model of niche prevalence (stage 08; BH across niches per term).
#      The model has WT as reference level: "tumor KO" is the effect in WT
#      hosts, "host KO" the effect in WT tumors (labels in params.yml).
#   c  is a niche the same mixture of cell types in every mouse: cell-type
#      composition of each niche in each mouse (stage 07, mice with at least
#      descriptive$niche_identity$min_cells cells of the niche). Under each
#      niche: median correlation of a mouse's composition with the mean of the
#      other mice (stage 07 niche identity).
# Reads the stage-07 per-cell plotting table (embeddings mode) and per-mouse
# tables (proportions mode), the stage-10 manifest and the stage-08 tables;
# no statistics here.
#
# Usage: Rscript figures/figS_niches.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "supplement_common.R"))
FIG <- "FigS_niches"
fd <- params$figures$descriptive; sn <- sup$niches
niches <- unlist(params$colocalization$niche$niches)
col_niche <- name_palette(pal$color.niche, unlist(fd$niche_levels))

# a
man <- stage_table("10_cellchat", "00_prepared_input", "representative_fov_manifest.csv")
slide_of <- unlist(lapply(names(params$study$slides), function(s) setNames(rep(s, length(params$study$slides[[s]])), params$study$slides[[s]])))
man[, fov_id := paste(slide_of[SampleID], fov, sep = "__")]
man[, label := sprintf("%s  (%s, FOV %d)\n%s cells, %d%% in %s", manuscript_niche, SampleID, fov,
                       format(n_cells, big.mark = ","), round(100 * niche_purity), manuscript_niche)]
cells <- stage_table("07_descriptive", "embeddings", "cells_umap_spatial_expression.csv.gz")
if (!"fov_id" %in% names(cells)) stop("The per-cell table has no fov_id column: re-run  Rscript scripts/07_descriptive.R embeddings")
cells <- cells[fov_id %chin% man$fov_id, .(cell_key, fov_id, NicheID, celltype.l2, x_slide_mm, y_slide_mm)]
chk <- merge(cells[, .N, by = fov_id], man[, .(fov_id, n_cells)], by = "fov_id")
if (nrow(chk) != nrow(man) || any(chk$N != chk$n_cells)) stop("Cells per field differ from the stage-10 manifest")
p_a <- fov_fields(cells, man, "NicheID", col_niche, flip_xy = isTRUE(fd$flip_xy), size = sn$point_size,
                  scale_bar_um = sn$scale_bar_um, ncol = 4, legend_title = "Niche")
save_source_data(merge(cells, man[, .(fov_id, manuscript_niche, SampleID, fov)], by = "fov_id"), FIG, paste0(FIG, "_a"))

# b: prevalence per mouse, and the model terms
prev <- stage_table("08_niche_reproducibility", "niche_prevalence_by_mouse.csv")
fields <- fread(design_file("fov_map.csv", root))[, .(n_fields = .N), by = mouse_id]
prev <- merge(prev, fields, by = "mouse_id")
key <- condition_key(prev)
prev[, `:=`(percent = 100 * niche_fraction, niche_id = factor(niche_id, levels = rev(niches)),
            group = factor(key[as.character(condition)], levels = key),
            mouse = sprintf("%s\n(%d)", sub(".*__", "", mouse_id), n_fields))]
prev[, mouse := factor(mouse, levels = unique(mouse[order(tissue_id)]))]
if (max(prev$percent) > sn$heat_max_percent) stop("Niche prevalence above figures$supplement$niches$heat_max_percent")
p_heat <- ggplot(prev, aes(mouse, niche_id, fill = percent)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.0f", percent), colour = percent > 0.55 * sn$heat_max_percent), size = 2.05, family = pub_font()) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(colours = unlist(sn$heat_colours), limits = c(0, sn$heat_max_percent), name = "Cells in niche\n(% of the mouse)") +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Mouse (fields imaged)", y = NULL) + theme_pub() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.spacing = unit(1.5, "mm"),
        legend.position = "left", legend.key.height = unit(5, "mm"), legend.key.width = unit(2.5, "mm"))
mod <- stage_table("08_niche_reproducibility", "niche_prevalence_factorial_models.csv")
terms <- unlist(sn$term_labels)
if (!setequal(mod$term, names(terms))) stop("Model terms differ from figures$supplement$niches$term_labels")
mod[, `:=`(niche_id = factor(niche_id, levels = rev(niches)), term = factor(terms[term], levels = terms),
           strong = q_value_BH < sn$q_highlight, head = "2 x 2 model across mice (q)")]
p_q <- ggplot(mod, aes(term, niche_id)) + geom_tile(aes(fill = strong), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", q_value_BH), fontface = ifelse(strong, "bold", "plain")), size = 2.05, family = pub_font()) +
  facet_grid(. ~ head) + scale_fill_manual(values = c(`FALSE` = "grey96", `TRUE` = "#FDD9A0"), guide = "none") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme_pub() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(),
        axis.text.x = element_text(lineheight = 0.9))
p_b <- p_heat + p_q + plot_layout(widths = c(uniqueN(prev$mouse_id), 0.46 * uniqueN(prev$mouse_id)))
save_source_data(prev[, .(mouse_id, condition, n_fields, niche_id, niche_cells, mouse_total_cells, percent)], FIG, paste0(FIG, "_b_prevalence"))
save_source_data(mod[, !c("strong", "head")], FIG, paste0(FIG, "_b_models"))

# c: composition of each niche in each mouse
idm <- stage_table("07_descriptive", "per_mouse", "niche_identity_by_mouse.csv")
ids <- stage_table("07_descriptive", "per_mouse", "niche_identity_summary.csv")
comp <- stage_table("07_descriptive", "per_mouse", "celltype.l2_fraction_by_niche_and_mouse.csv")
comp <- merge(comp, idm[, .(mouse_id, NicheID)], by = c("mouse_id", "NicheID"))          # profiles with enough cells
pooled <- comp[, .(n = sum(n_cells)), by = .(NicheID, celltype.l2)][, share := n / sum(n), by = NicheID]
shown <- intersect(names(col_l2), pooled[, .(m = max(share)), by = celltype.l2][m >= sn$min_share_shown, celltype.l2])
comp[, type := ifelse(celltype.l2 %chin% shown, celltype.l2, sn$other_label)]
bars <- comp[, .(fraction = sum(fraction)), by = .(mouse_id, condition, tissue_id, NicheID, type)]
bars[, `:=`(type = factor(type, levels = c(shown, sn$other_label)), condition = factor(condition, levels = cond_levels))]
strip <- setNames(sprintf("%s\nr = %.2f", ids$NicheID, ids$median_r_own_niche), ids$NicheID)
bars[, niche := factor(strip[NicheID], levels = strip[intersect(niches, names(strip))])]
bars[, mouse := factor(mouse_id, levels = unique(mouse_id[order(condition, tissue_id)]))]
marks <- unique(bars[, .(mouse, niche, condition)])
p_c <- ggplot(bars, aes(mouse, fraction)) + geom_col(aes(fill = type), width = 0.9) +
  geom_point(data = marks, aes(y = -0.045, colour = condition, shape = condition), size = 0.9) +
  facet_grid(. ~ niche, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(col_l2[shown], setNames("grey80", sn$other_label)), name = NULL) +
  scale_colour_manual(values = cond_cols, drop = FALSE, name = NULL) + scale_shape_manual(values = cond_shapes, drop = FALSE, name = NULL) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.01, 0))) +
  guides(fill = guide_legend(nrow = 2, order = 1), colour = guide_legend(nrow = 1, order = 2, override.aes = list(size = 1.6)),
         shape = guide_legend(nrow = 1, order = 2)) +
  labs(x = "Mice with the niche (one bar per mouse)", y = "Cells of the niche") + theme_pub() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        panel.spacing = unit(1.2, "mm"), legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"),
        strip.text = element_text(size = 6.5, lineheight = 0.95))
save_source_data(bars[, .(NicheID, mouse_id, condition, celltype = type, fraction)], FIG, paste0(FIG, "_c_composition"))
save_source_data(idm, FIG, paste0(FIG, "_c_identity_by_mouse")); save_source_data(ids, FIG, paste0(FIG, "_c_identity_summary"))

fig <- block(p_a, "a") / block(p_b, "b") / block(p_c, "c") + plot_layout(heights = c(1.7, 0.95, 1.2))
save_panel(fig, FIG, FIG, 183, 235, root = root, paths = paths)
message("Supplementary figure written: ", FIG, " (", n_mice, " mice)")
