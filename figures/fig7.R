#!/usr/bin/env Rscript
# Figure 7 panels (letters of the R1 figure). Figure scripts do no statistics:
# they read stage outputs.
#
#   7A  share of niches T6 and T7 among the cells of the tumor nodules, by sample
#   7B  cell-type composition of T6 and T7                (both: stage 07 proportions)
#   7C  marker genes of the niches (the five with the largest log2 fold change
#       per niche, stage 07 markers), dot plot across niches
#   7D  interferon-response genes by cell type (dot plot)
#   7E  CellChat, representative T6 field: the CCL pathway (stage 10)
#   7F  chemokines and their receptors by cell type (dot plot)
#       (7C, 7D, 7F: stage 07 expression)
#   Panels 7H-J (fields of view) are drawn by scripts/14_fov_images.R.
#   7G  co-localization within T6, all cells of the niche taken together
#       (stage 11 pooled; no mouse structure; authors' decision of 4 Dec 2026).
#       Fig7G_pooled_z is the manuscript panel (z-score of the submitted test);
#       Fig7G_pooled_log2 is the effect size, for the source data.
#   7G_mouse  the same niche at mouse level (stage 11 niche; mean mouse-level
#       z). Not in the manuscript; kept for studies with identified animals.
#       File Fig7G_mouse.
#   7K  InSituCor: contribution of each cell type to the genes of the
#       interferon-response module, from the corrected all-cells run chosen for
#       the manuscript (params insitucor$allcells$manuscript_version; stage 12
#       allcells: neighbours on the same slide). The module is the one of that
#       run that shares most genes with the submitted module. Drawn at final
#       size for Fig. 7 (place at 100%). File Fig7K_R1.
#   7K_submitted  the panel of the submitted run (deposited result, stage 12
#       pooled_tables), in which cells of the two slides were neighbours and
#       cell type was not conditioned on (docs/ANALYSIS_NOTES.md, note 7).
#       Kept for the record. File Fig7K_submitted.
#   7K_within_slide  the same panel from the corrected all-cells runs (stage 12
#       allcells: neighbours on the same slide), one file per version:
#       Fig7K_within_slide_frozen (the submitted module, re-scored),
#       _group (modules rediscovered, conditioned on group as submitted) and
#       _celltype (rediscovered, conditioned on cell type); in the last two the
#       module shown is the one sharing most genes with the submitted module.
#   7K_compare  the submitted panel and the three corrected versions in one
#       layout (same order of cell types and genes, one colour scale).
# Ported from the InSituCor block of Rscripts/scratch_space_code.R (pheatmap
# defaults kept, as published). Other Figure 7 panels are added as their
# stages are ported.
#
# Usage: Rscript figures/fig7.R [panel ...]   (default: the manuscript panels)

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("plotting.R", "plot_insitucor.R", "plot_cellchat.R")) source(file.path(root, "R", f))
source(file.path(root, "figures", "coloc_common.R"))
source(file.path(root, "figures", "descriptive_common.R"))
ic <- params$figures$insitucor
focus_niche <- params$figures$colocalization$fig7G_niche           # T6

panel_A <- function() {
  keep <- unique(c(focus_niche, "T7"))
  t <- prop_table("Tumor_nodules_only_niche_assignments_percent_by_SampleID.csv")
  p <- focus_bar(t, "Sample ID", "Niche", keep, col_niche, cond_levels, y_title = "Proportion of tumor", other = "Other niches", label = FALSE)
  save_panel(p, "Fig7", "Fig7A", 45, 42, root = root, paths = paths)
  save_source_data(t[Niche %chin% keep], "Fig7", "Fig7A")
}

panel_B <- function() {
  keep <- unlist(fd$fig7B_celltypes); niches <- unique(c(focus_niche, "T7"))
  t <- prop_table("Integrated_celltype.l2_percent_by_niche_assignments.csv")[Niche %chin% niches]
  p <- focus_bar(t, "Niche", "Cell type", keep, col_l2, niches, y_title = "Proportion of cell type", label = FALSE) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
  save_panel(p, "Fig7", "Fig7B", 62, 42, root = root, paths = paths)
  save_source_data(t, "Fig7", "Fig7B")
}

dot_panel <- function(set, group, file, w, h, ...) {
  t <- expr_table(set)
  save_panel(dot_plot(t, group, ...), "Fig7", file, w, h, root = root, paths = paths)
  save_source_data(t, "Fig7", file)
}
panel_C <- function() dot_panel("fig7C", "NicheID", "Fig7C", 150, 55, group_levels = unlist(fd$niche_levels), x_angle = 90, border = TRUE)
panel_D <- function() dot_panel("fig7D", "celltype.l2", "Fig7D", 80, 70)
panel_F <- function() dot_panel("fig7F", "celltype.l2", "Fig7F", 72, 70)

panel_E <- function() {                      # CellChat, representative field of the niche: one pathway
  net <- read_cellchat_table("representative_interaction_networks_T1_T8.csv", root, paths)
  order <- intersect(unlist(params$cellchat$celltype_order), unique(c(net$source, net$target)))
  e <- read_cellchat_table("representative_pathway_edges.csv", root, paths)[manuscript_niche == focus_niche & pathway == fd$fig7_pathway]
  if (!nrow(e)) stop("No ", fd$fig7_pathway, " edge in ", focus_niche)
  f <- cellchat_field(net, focus_niche, "interaction_weight")
  p <- cellchat_circle(e[, .(source, target, weight = prob)], f$nodes, order, col_l2, w_max = max(e$prob), n_max = max(net$source_cell_count),
                       title = sprintf("%s network (%s)", fd$fig7_pathway, focus_niche), label_size = 4.5)
  save_panel(p, "Fig7", "Fig7E", 75, 52, root = root, paths = paths)
  save_source_data(e, "Fig7", "Fig7E")
}

panel_K_submitted <- function() {
  m <- ic$fig7K_module
  d <- read_insitucor_table("pooled_attribution_all_modules.csv", root, paths)[module == m]
  if (!nrow(d)) stop("Module not in the pooled result: ", m)
  A <- long_to_matrix(d, "celltype", "gene", "attribution")
  p <- pooled_heatmap(A, c("white", "darkblue"), legend_title = "Attribution r",
                      main = paste0(m, "\ncontribution of cell types to module genes"))
  save_panel(p, "Fig7", "Fig7K_submitted", 120, 100, root = root, paths = paths)
  save_source_data(d, "Fig7", "Fig7K_submitted")
}

# The module of Fig. 7K in the corrected all-cells runs (stage 12 allcells_tables).
allcells_k <- function() {
  long <- read_allcells_table("fig7K_module_all_versions.csv", root, paths)
  agree <- read_allcells_table("module_match_and_attribution_agreement.csv", root, paths)[module == ic$fig7K_module]
  what <- c(submitted = "Submitted (cells of both slides as neighbours)", frozen = "Submitted module, neighbours on the same slide",
            vapply(params$insitucor$allcells$versions, function(v) paste0("Rediscovered, ", v$label), ""))
  list(long = long, agree = agree, what = what)
}

# Manuscript panel: the interferon module in the corrected run chosen for the manuscript, at final size.
panel_K <- function() {
  v <- params$insitucor$allcells$manuscript_version
  d <- allcells_k()$long[source == v]
  if (!nrow(d)) stop("No counterpart of ", ic$fig7K_module, " in the run `", v, "` (stage 12 allcells_tables)")
  A <- long_to_matrix(d, "celltype", "gene", "attribution")
  p <- pooled_heatmap(A, c("white", "darkblue"), legend_title = ic$legend_title, main = ic$fig7K_title,
                      fontsize = ic$fontsize, treeheight = ic$treeheight)
  save_panel(p, "Fig7", "Fig7K_R1", ic$fig7K_size_mm[[1]], ic$fig7K_size_mm[[2]], root = root, paths = paths)
  save_source_data(d, "Fig7", "Fig7K_R1")
  message(sprintf("Fig. 7K: module %s (%d genes) of the run `%s`; %g x %g mm", unique(d$module), uniqueN(d$gene), v,
                  ic$fig7K_size_mm[[1]], ic$fig7K_size_mm[[2]]))
}

panel_K_within_slide <- function() {
  k <- allcells_k()
  for (s in setdiff(unique(k$long$source), "submitted")) {
    d <- k$long[source == s]
    A <- long_to_matrix(d, "celltype", "gene", "attribution")
    p <- pooled_heatmap(A, c("white", "darkblue"), legend_title = "Attribution r",
                        main = paste0(unique(d$module), "\ncontribution of cell types to module genes"))
    save_panel(p, "Fig7", paste0("Fig7K_within_slide_", s), 120, 100, root = root, paths = paths)
    save_source_data(d, "Fig7", paste0("Fig7K_within_slide_", s))
  }
}

panel_K_compare <- function() {
  k <- allcells_k()
  sub <- k$long[source == "submitted"]
  celltypes <- sub[, .(m = mean(attribution)), by = celltype][order(-m), celltype]
  genes <- unique(sub[order(gene_order), gene])
  ag <- k$agree[match(k$long$source, source)]
  k$what <- vapply(k$what, function(x) paste(strwrap(x, 52), collapse = "\n"), "")
  k$long[, label := ifelse(source == "submitted", sprintf("%s\n%s, %d genes", k$what[source], module, uniqueN(sub$gene)),
                           sprintf("%s\n%s, %d genes (%d of the submitted %d)\nagreement with the submitted values: Spearman %.2f",
                                   k$what[source], module, ag$matched_n_genes, ag$n_shared, ag$n_genes, ag$spearman))]
  p <- attribution_comparison(k$long, celltypes, genes)
  save_panel(p, "Fig7", "Fig7K_compare", 183, 160, root = root, paths = paths)
  save_source_data(k$long, "Fig7", "Fig7K_compare")
}

panel_G <- function() save_triangle_pooled(params$figures$colocalization$fig7G_niche, "Fig7", "Fig7G_pooled")

panel_G_mouse <- function() {
  summ <- read_coloc_table("11_colocalization", "niche", "niche_colocalization_mouse_summary.csv", root, paths)
  n <- params$figures$colocalization$fig7G_niche
  save_triangle(summ, n, "Fig7", "Fig7G_mouse")
}

manuscript <- list(A = panel_A, B = panel_B, C = panel_C, D = panel_D, E = panel_E, F = panel_F, G = panel_G, K = panel_K)
panels <- c(manuscript, list(G_MOUSE = panel_G_mouse, K_SUBMITTED = panel_K_submitted,
                             K_WITHIN_SLIDE = panel_K_within_slide, K_COMPARE = panel_K_compare))
args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) toupper(sub("^(Fig)?7", "", args, ignore.case = TRUE)) else names(manuscript)
todo[todo == "G_POOLED"] <- "G"                                  # earlier name of the all-cells panel
if (length(bad <- setdiff(todo, names(panels)))) stop("Panel(s) not implemented: ", paste(bad, collapse = ", "))
run_each(panels[todo], "Fig. 7")
