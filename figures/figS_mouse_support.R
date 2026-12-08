#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Supplementary figure "mouse-level support for Fig. 6 and 7": the T-cell and
# tumor-cell findings with the mouse as the unit (Reviewer 2, comment 6;
# Reviewer 3, minor point 3).
#   a  the five prespecified cell pairs within niches T6 and T7 (40 um), one
#      point per mouse; Wilcoxon against 0, BH over the five pairs per niche
#      (stage 11 niche)
#   b  exhaustion transcripts in T cells, one dot per mouse (stage 09,
#      pseudobulk; edgeR quasi-likelihood)
#   c  apoptosis transcripts in tumor cells, one dot per mouse (stage 09)
# Above each gene of b and c: the host effect (OPN-KO minus WT host) over all
# tumors and within each tumor genotype, with the BH q over the genes of the
# analysis (params figures$supplement$host_contrasts). No statistics here.
#
# Usage: Rscript figures/figS_mouse_support.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "supplement_common.R"))
for (f in c("plot_colocalization.R", "plot_pseudobulk.R")) source(file.path(root, "R", f))
FIG <- "FigS_mouse_support"
hc <- sup$host_contrasts

# a
targets <- coloc_targets(params$colocalization$target_pairs, params$figures$colocalization$pair_labels)
pts <- stage_table("11_colocalization", "niche", "T6_T7_target_pairs_by_mouse.csv")
tests <- stage_table("11_colocalization", "niche", "T6_T7_target_pair_mouse_level_tests.csv")
key <- condition_key(pts)
p_a <- focal_pair_panel(pts, tests, targets, cond_levels, cond_cols, cond_shapes, key) +
  labs(title = NULL, subtitle = NULL, colour = NULL, shape = NULL) +
  theme(legend.position = "right", strip.background = element_blank())
save_source_data(pts[estimable == TRUE], FIG, paste0(FIG, "_a_points")); save_source_data(tests, FIG, paste0(FIG, "_a_tests"))

# b, c
genes_row <- function(analysis, genes, y_title, panel) {
  r <- read_pb_results(analysis, root, paths)
  p <- pb_gene_panels(r$expr[gene %chin% genes], r$contrasts, genes, cond_levels, cond_cols,
                      y_title = c(y_title, rep(list(NULL), length(genes) - 1)), effect_labels = hc, n_labels = FALSE)
  save_source_data(r$expr[gene %chin% genes], FIG, paste0(FIG, "_", panel, "_points"))
  save_source_data(r$contrasts[gene %chin% genes & contrast %chin% names(hc)], FIG, paste0(FIG, "_", panel, "_contrasts"))
  wrap_plots(p, nrow = 1)
}
p_b <- genes_row(sup$exhaustion$analysis, unlist(sup$exhaustion$genes), "T-cell expression\n(log2 CPM)", "b")
ap <- sup$apoptosis$analysis
p_c <- genes_row(ap, unlist(params$pseudobulk_genes$analyses[[ap]]$genes), "Tumor-cell expression\n(log2 CPM)", "c")
note <- "b, c: above each gene, the host effect (OPN-KO minus WT host) as log2 fold change (q), over all tumors and within WT and OPN-KO tumors"

fig <- block(p_a, "a") / block(p_b, "b") / block(p_c, "c") + plot_layout(heights = c(0.95, 1, 1)) +
  plot_annotation(caption = note, theme = theme(plot.caption = element_text(size = 6, hjust = 0, family = pub_font())))
save_panel(fig, FIG, FIG, 183, 200, root = root, paths = paths)
message("Supplementary figure written: ", FIG, " (", n_mice, " mice)")
