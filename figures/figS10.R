#!/usr/bin/env Rscript
# Supplementary Figure 10: InSituCor, contribution of cell types to the modules.
#   A  (default) cell-type involvement in the modules of the corrected
#      all-cells run chosen for the manuscript (params
#      insitucor$allcells$manuscript_version; stage 12 allcells: neighbours on
#      the same slide), for the modules of at least
#      figures$insitucor$figS10$min_genes genes. File FigS10; the source
#      data hold all modules, with the number of genes and whether drawn.
#   submitted  the figure of the submitted run (deposited result, stage 12
#      pooled_tables): a = involvement in all 37 modules, b-d = attribution to
#      the genes of the three modules in figures$insitucor$figS10_submitted_modules. Those
#      three modules do not come back when cell type is conditioned on
#      (docs/ANALYSIS_NOTES.md, note 7). Kept for the record.
#      Files FigS10_submitted_a ... FigS10_submitted_d.
# pheatmap defaults (Euclidean distance, complete linkage) are kept, as published.
# Ported from the InSituCor block of Rscripts/scratch_space_code.R.
#
# Usage: Rscript figures/figS10.R [A|submitted ...]   (default: A)

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("plotting.R", "plot_insitucor.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
ic <- params$figures$insitucor
fig <- "FigS10"

panel_A <- function() {
  v <- params$insitucor$allcells$manuscript_version; st <- ic$figS10
  inv <- read_allcells_table(paste0(v, "_celltype_involvement.csv"), root, paths)
  size <- read_allcells_table(paste0(v, "_modules.csv"), root, paths)[, .(n_genes = .N), by = module]
  inv <- merge(inv, size, by = "module", sort = FALSE)
  inv[, drawn := n_genes >= st$min_genes]
  M <- long_to_matrix(inv[drawn == TRUE], "module", "celltype", "involvement")
  p <- pooled_heatmap(M, c("blue", "red"), legend_title = ic$legend_title, main = st$title,
                      fontsize = ic$fontsize, treeheight = ic$treeheight)
  save_panel(p, fig, "FigS10", st$size_mm[[1]], st$size_mm[[2]], root = root, paths = paths)
  save_source_data(inv, fig, "FigS10")
  message(sprintf("Fig. S10: %d of the %d modules of the run `%s` (at least %d genes); %g x %g mm", nrow(M), uniqueN(inv$module), v,
                  st$min_genes, st$size_mm[[1]], st$size_mm[[2]]))
}

panel_submitted <- function() {
  inv <- read_insitucor_table("pooled_celltype_involvement.csv", root, paths)
  M <- long_to_matrix(inv, "module", "celltype", "involvement")
  p <- pooled_heatmap(M, c("blue", "red"), legend_title = "Involvement",
                      main = "Contribution of cell types to module scores\n(submitted run)")
  save_panel(p, fig, "FigS10_submitted_a", 160, 170, root = root, paths = paths)
  save_source_data(inv, fig, "FigS10_submitted_a")
  att <- read_insitucor_table("pooled_attribution_all_modules.csv", root, paths)
  for (i in seq_along(ic$figS10_submitted_modules)) {
    m <- ic$figS10_submitted_modules[[i]]
    d <- att[module == m]
    if (!nrow(d)) stop("Module not in the pooled result: ", m)
    A <- long_to_matrix(d, "celltype", "gene", "attribution")
    w <- max(110, 60 + 3.6 * ncol(A))
    p <- pooled_heatmap(A, c("white", "darkblue"), legend_title = "Attribution r",
                        main = paste0(m, "\ncontribution of cell types to module genes\n(submitted run)"))
    panel <- paste0("FigS10_submitted_", letters[i + 1])
    save_panel(p, fig, panel, w, 105, root = root, paths = paths)
    save_source_data(d, fig, panel)
  }
}

panels <- list(A = panel_A, SUBMITTED = panel_submitted)
args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) toupper(args) else "A"
if (length(bad <- setdiff(todo, names(panels)))) stop("Panel(s) not implemented: ", paste(bad, collapse = ", "))
for (k in todo) { panels[[k]](); message("Supplementary Fig. S10 (", k, ") written") }
