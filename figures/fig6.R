#!/usr/bin/env Rscript
# Figure 6 panels (letters of the R1 figure). Figure scripts do no statistics:
# they read stage outputs.
#
#   6A  share of T cells among the cells of the tumor nodules, by sample
#   6B  share of T cells in each tumor niche          (both: stage 07 proportions)
#   6D  co-localization within T6 and T7, all cells of the niche taken
#       together (stage 11 pooled, 40 um; no mouse structure; authors' decision
#       of 4 Dec 2026). Files Fig6D_<niche>_z: the manuscript panel, the
#       z-score of the submitted test (index-fixed null). Fig6D_<niche>_log2:
#       log2(observed / expected), the effect size, for the source data.
#   6E  cytotoxicity and exhaustion transcripts in T cells across the tumor
#       niches (dot plot)
#   6J  apoptosis transcripts in tumor cells by sample (mean of the
#       log-normalized expression)
#   6O  Spp1 receptors by cell type (dot plot)        (6E, 6J, 6O: stage 07 expression)
#   Panels 6C and 6M (fields of view) are drawn by scripts/14_fov_images.R;
#   the other panels of the figure are not CosMx data.
#
# Not in the manuscript (mouse level; kept for studies with identified animals):
#   6D_mouse          the same niches, mean mouse-level permutation z (stage 11
#                     niche, 40 um; >= 3 mice per pair). Files Fig6D_mouse_<niche>.
#   apoptosis_mouse   apoptosis transcripts in tumor cells, one dot per mouse
#                     (stage 09, fig6k_apoptosis): edgeR-QL host effect, 95% CI
#                     and q per gene; and the factorial contrasts for every gene
#                     with the Casp8 leave-one-mouse-out. Files Fig6_apoptosis_mouse*.
# Ported from Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R,
# plot_figure6k_apoptosis_mouse_revision_2026.R and
# plot_publication_niche_colocalization_figures.R.
#
# Usage: Rscript figures/fig6.R [panel ...]   (default: the manuscript panels)

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("plotting.R", "plot_pseudobulk.R")) source(file.path(root, "R", f))
source(file.path(root, "figures", "coloc_common.R"))
source(file.path(root, "figures", "descriptive_common.R"))
tumor_niches <- unlist(params$descriptive$levels$niche)
pbc <- params$figures$pseudobulk
cond_colours <- unlist(pbc$condition_colours)

panel_apoptosis_mouse <- function() {
  a <- params$pseudobulk_genes$analyses$fig6k_apoptosis
  genes <- unlist(a$genes)
  r <- read_pb_results("fig6k_apoptosis", root, paths)
  save_source_data(r$expr, "Fig6", "Fig6_apoptosis_mouse")
  p <- pb_gene_panels(r$expr, r$contrasts, genes, cond_levels, cond_colours,
                      y_title = c("Tumor-cell expression\n(log2 CPM)", rep(list(NULL), length(genes) - 1)))
  save_panel(wrap_plots(p, nrow = 1), "Fig6", "Fig6_apoptosis_mouse", 183, 70, root = root, paths = paths)

  fo <- pb_forest(r$contrasts, genes, x_breaks = seq(-0.6, 0.9, by = 0.3), x_limits = c(-0.64, 0.94))
  lo <- pb_loo_detail(r$loo, r$contrasts, pbc$fig6k_loo_gene, x_breaks = seq(0, 0.8, by = 0.2), x_limits = c(-0.02, 0.86))
  save_source_data(r$contrasts[contrast %in% PB_CONTRASTS], "Fig6", "Fig6_apoptosis_mouse_supplement_a")
  save_source_data(r$loo[gene == pbc$fig6k_loo_gene & contrast == PB_CONTRASTS[1]], "Fig6", "Fig6_apoptosis_mouse_supplement_b")
  s <- fo / lo + plot_layout(heights = c(1.45, 1)) + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 8, face = "bold"))
  save_panel(s, "Fig6", "Fig6_apoptosis_mouse_supplement", 183, 118, root = root, paths = paths)
}

panel_D <- function() {
  for (n in unlist(params$figures$colocalization$fig6D_niches)) save_triangle_pooled(n, "Fig6", paste0("Fig6D_", n))
}

panel_D_mouse <- function() {
  summ <- read_coloc_table("11_colocalization", "niche", "niche_colocalization_mouse_summary.csv", root, paths)
  for (n in unlist(params$figures$colocalization$fig6D_niches)) save_triangle(summ, n, "Fig6", paste0("Fig6D_mouse_", n))
}

# T cells among the cells of the tumor nodules (A, by sample) and of each tumor niche (B)
panel_A <- function() {
  t <- prop_table("Tumor_nodules_only_celltype.l2_percent_by_SampleID.csv")
  p <- focus_bar(t, "Sample ID", "Cell type", "T Cells", col_l2, cond_levels, y_title = "Proportion inside tumor") +
    theme(legend.position = "none")
  save_panel(p, "Fig6", "Fig6A", 30, 42, root = root, paths = paths)
  save_source_data(t[`Cell type` == "T Cells"], "Fig6", "Fig6A")
}

panel_B <- function() {
  t <- prop_table("Integrated_celltype.l2_percent_by_niche_assignments.csv")[Niche %chin% tumor_niches]
  p <- focus_bar(t, "Niche", "Cell type", "T Cells", col_l2, tumor_niches, y_title = "Proportion of cell type", x_title = "Tumor niche") +
    scale_fill_manual(values = c("Other cell types" = "grey88", "T Cells" = unname(col_l2[["T Cells"]])),
                      labels = c("Other cell types" = "Other cell types", "T Cells" = "T cells"), name = NULL) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
  save_panel(p, "Fig6", "Fig6B", 62, 42, root = root, paths = paths)
  save_source_data(t[`Cell type` == "T Cells"], "Fig6", "Fig6B")
}

panel_E <- function() {
  t <- expr_table("fig6E")[NicheID %chin% tumor_niches]
  p <- dot_plot(t, "NicheID", group_levels = tumor_niches) + labs(y = "Tumor niche")
  save_panel(p, "Fig6", "Fig6E", 62, 70, root = root, paths = paths)
  save_source_data(t, "Fig6", "Fig6E")
}

panel_J <- function() {
  t <- expr_table("fig6J")
  p <- expression_bars(t, "SampleID", cond_levels, y_title = "Mean expression in\ntumor cells")
  save_panel(p, "Fig6", "Fig6J", 70, 42, root = root, paths = paths)
  save_source_data(t, "Fig6", "Fig6J")
}

panel_O <- function() {
  t <- expr_table("fig6O")
  p <- dot_plot(t, "celltype.l2")
  save_panel(p, "Fig6", "Fig6O", 72, 62, root = root, paths = paths)
  save_source_data(t, "Fig6", "Fig6O")
}

manuscript <- list(A = panel_A, B = panel_B, D = panel_D, E = panel_E, J = panel_J, O = panel_O)
panels <- c(manuscript, list(D_MOUSE = panel_D_mouse, APOPTOSIS_MOUSE = panel_apoptosis_mouse))
args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) toupper(sub("^(Fig)?6", "", args, ignore.case = TRUE)) else names(manuscript)
if (length(bad <- setdiff(todo, names(panels)))) stop("Panel(s) not implemented: ", paste(bad, collapse = ", "))
run_each(panels[todo], "Fig. 6")
