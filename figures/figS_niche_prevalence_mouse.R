#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Niche prevalence and focal co-localization with one value per mouse.
#   a  niche prevalence per mouse (stage 08)
#   b  five prespecified cell pairs in T6/T7 at 40 um, one point per mouse
#      (stage 11 niche: Wilcoxon vs 0, BH across five pairs within niche)
# Ported from Rscripts/plot_publication_niche_colocalization_figures.R.
# Usage: Rscript figures/figS_niche_prevalence_mouse.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "coloc_common.R"))

prev <- read_coloc_table("08_niche_reproducibility", NULL, "niche_prevalence_by_mouse.csv", root, paths)
pts <- niche_tab("T6_T7_target_pairs_by_mouse.csv")
tests <- niche_tab("T6_T7_target_pair_mouse_level_tests.csv")
p_a <- prevalence_panel(prev, cond_levels, coloc_cols, unlist(params$colocalization$niche$niches))
p_b <- focal_pair_panel(pts, tests, targets, cond_levels, coloc_cols)
s <- (p_a / p_b) + plot_layout(heights = c(1.12, 1)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
save_panel(s, "FigS_niche_prevalence_mouse", "FigS_niche_prevalence_mouse", 183, 205, root = root, paths = paths)
save_source_data(prev, "FigS_niche_prevalence_mouse", "FigS_niche_prevalence_mouse_a")
save_source_data(pts[estimable == TRUE], "FigS_niche_prevalence_mouse", "FigS_niche_prevalence_mouse_b_points"); save_source_data(tests, "FigS_niche_prevalence_mouse", "FigS_niche_prevalence_mouse_b_tests")
message("Figure written (mouse level; not in the manuscript)")
