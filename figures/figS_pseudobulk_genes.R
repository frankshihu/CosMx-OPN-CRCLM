#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Supplementary figures: cytotoxicity/checkpoint/exhaustion transcripts,
# mouse-level pseudobulk (stage 09 analyses tumor_immune and tcell_immune;
# not in the manuscript). For each cell scope: one panel per gene (one dot per
# mouse), plus factorial contrasts and the leave-one-mouse-out range.
# Ported from Rscripts/plot_figure6k_immune_gene_mouse_revision_2026.R and its
# T-cell wrapper (layout unchanged).
#
# Usage: Rscript figures/figS_pseudobulk_genes.R [tumor_immune|tcell_immune ...]

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("plotting.R", "plot_pseudobulk.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
cond_levels <- condition_labels(params)
cond_colours <- unlist(params$figures$pseudobulk$condition_colours)
scope_label <- c(tumor_immune = "Tumor-cell expression\n(log2 CPM)", tcell_immune = "T-cell expression\n(log2 CPM)")
fig_name <- c(tumor_immune = "FigS_immune_genes_tumor", tcell_immune = "FigS_immune_genes_Tcell")

draw <- function(analysis) {
  genes <- unlist(params$pseudobulk_genes$analyses[[analysis]]$genes)
  r <- read_pb_results(analysis, root, paths)
  fig <- fig_name[[analysis]]
  save_source_data(r$expr, fig, paste0(fig, "_genes"))
  ytl <- lapply(seq_along(genes), function(i) if (i %% 4L == 1L) scope_label[[analysis]] else NULL)
  p <- pb_gene_panels(r$expr, r$contrasts, genes, cond_levels, cond_colours, y_title = ytl)
  save_panel(wrap_plots(p, ncol = 4), fig, paste0(fig, "_genes"), 183, 112, root = root, paths = paths)
  # x range from the data (the legacy script fixed it at -0.84..1.22, which clipped the T-cell estimates)
  fc <- r$contrasts[contrast %in% PB_CONTRASTS]
  lim <- range(c(-0.84, 1.22, fc$conf_low_95, fc$conf_high_95, r$loo_summary$min_logFC, r$loo_summary$max_logFC), na.rm = TRUE)
  lim <- lim + c(-1, 1) * 0.04 * diff(lim)
  brk <- pretty(lim, n = 6); brk <- brk[brk >= lim[1] & brk <= lim[2]]
  fo <- pb_forest(r$contrasts, genes, x_breaks = brk, x_limits = lim)
  lo <- pb_loo_range(r$loo_summary, r$contrasts, genes, x_breaks = brk, x_limits = lim)
  save_source_data(merge(r$contrasts[contrast %in% PB_CONTRASTS], r$loo_summary, by = "gene", all.x = TRUE),
                   fig, paste0(fig, "_robustness"))
  s <- fo / lo + plot_layout(heights = c(1.42, 1)) + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 8, face = "bold"))
  save_panel(s, fig, paste0(fig, "_robustness"), 183, 132, root = root, paths = paths)
}

args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) args else names(fig_name)
if (length(bad <- setdiff(todo, names(fig_name)))) stop("Unknown analysis: ", paste(bad, collapse = ", "))
for (a in todo) { draw(a); message("Supplementary pseudobulk figure written: ", a) }
