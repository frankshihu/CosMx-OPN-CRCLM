#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Co-localization at mouse level: all tumor niches, and five pairs by condition.
#   B    triangle heatmaps for T1-T8 (contact sheet; stage 11 niche)
#   C-D  five targeted pairs in all tumor-object cells (stage 11 condition,
#        40 um, labels permuted within FOV): mouse-level values by condition
#        and the 2 x 2 factorial coefficients. R1 replacement of the legacy
#        sample-level panels.
#   A    (CellChat SPP1 centrality) is added with the CellChat figures.
# Usage: Rscript figures/figS_coloc_niches.R [B C]   (default: B C)
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "coloc_common.R"))

panel_B <- function() {
  summ <- niche_tab("niche_colocalization_mouse_summary.csv")
  niches <- unlist(params$colocalization$niche$niches)
  tri <- lapply(niches, function(n) save_triangle(summ, n, "FigS_coloc_niches", paste0("FigS_coloc_niches_B_", n)))
  save_panel(wrap_plots(tri, ncol = 2), "FigS_coloc_niches", "FigS_coloc_niches_B", 360, 660, root = root, paths = paths, tiff = FALSE)
}
panel_C <- function() {        # C and D
  cfg <- params$colocalization$condition
  mouse <- cond_tab("targeted_colocalization_by_mouse.csv")[graph == cfg$primary_graph & null_model == "within_fov" &
                                                            estimable == TRUE]
  coefs <- cond_tab("factorial_model_coefficients.csv")[graph == cfg$primary_graph & null_model == "within_fov"]
  s <- (condition_pair_panel(mouse, targets, cond_levels, coloc_cols) /
        condition_coef_panel(coefs, targets, unlist(cc$term_labels))) +
    plot_layout(heights = c(1.2, 0.8)) + plot_annotation(tag_levels = list(c("c", "d"))) &
    theme(plot.tag = element_text(size = 8, face = "bold"))
  save_panel(s, "FigS_coloc_niches", "FigS_coloc_niches_CD", 183, 130, root = root, paths = paths)
  save_source_data(mouse, "FigS_coloc_niches", "FigS_coloc_niches_C"); save_source_data(coefs, "FigS_coloc_niches", "FigS_coloc_niches_D")
}
panels <- list(B = panel_B, C = panel_C)
args <- toupper(sub("^(Fig)?S7", "", commandArgs(trailingOnly = TRUE), ignore.case = TRUE))
args <- args[nzchar(args)]; args[args %in% c("D", "CD")] <- "C"
todo <- if (length(args)) unique(args) else names(panels)
if (length(bad <- setdiff(todo, names(panels)))) stop("Panel(s) not implemented: ", paste(bad, collapse = ", "))
for (k in todo) { panels[[k]](); message("Panel ", k, " written (mouse level; not in the manuscript)") }
