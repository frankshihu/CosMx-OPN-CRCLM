#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Sensitivity of the mouse-level co-localization to the neighborhood radius.
#   a-b  matched mouse estimates at 30 and 50 vs 40 um (descriptive Spearman)
#   c    five T6/T7 pairs across radii (Wilcoxon vs 0, BH within niche x radius)
# Statistics: scripts/11_colocalization.R radius. Ported from
# Rscripts/plot_publication_niche_colocalization_figures.R.
# Usage: Rscript figures/figS_coloc_radius.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "coloc_common.R"))

matched <- niche_tab("radius_matched_estimates.csv")
metrics <- niche_tab("radius_agreement_metrics.csv")
foc <- niche_tab("radius_target_pairs_by_mouse.csv")
tests <- niche_tab("radius_target_pair_tests.csv")
s <- (radius_scatter_panel(matched, metrics) / radius_focal_panel(foc, tests, targets)) +
  plot_layout(heights = c(0.88, 1.25)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
save_panel(s, "FigS_coloc_radius", "FigS_coloc_radius", 183, 195, root = root, paths = paths)
save_source_data(matched, "FigS_coloc_radius", "FigS_coloc_radius_ab"); save_source_data(metrics, "FigS_coloc_radius", "FigS_coloc_radius_ab_metrics")
save_source_data(foc, "FigS_coloc_radius", "FigS_coloc_radius_c_points"); save_source_data(tests, "FigS_coloc_radius", "FigS_coloc_radius_c_tests")
message("Figure written (mouse level; not in the manuscript)")
