#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# InSituCor mouse-level replication.
# Reads stage-12 tables (results/12_insitucor/02_source_data/); no statistics here.
#   a  module coherence per mouse (Wilcoxon vs 0, BH over 4 modules; stage 12)
#   b  mouse vs pooled attribution-profile similarity (descriptive)
#   c  recurrence of the pooled top-two cell types (95% Wilson CI)
#   d  target-niche enrichment (Wilcoxon vs 0, BH over 2 prespecified tests; stage 12)
# Ported from Rscripts/plot_insitucor_mouse_replication_2026.R (layout unchanged;
# the jitter now has a fixed seed; panel c no longer squeezes panel a).
#
# Usage: Rscript figures/figS_insitucor_mouse.R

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
labs_mod <- unlist(ic$module_labels)
cols <- unlist(ic$condition_colours); shp <- unlist(ic$condition_shapes)
cond_levels <- condition_labels(params)   # manuscript order (Fig. 1H) for points and legend
cols <- cols[cond_levels]; shp <- shp[cond_levels]
tab <- function(f) read_insitucor_table(f, root, paths)
mod_factor <- function(m) factor(labs_mod[m], levels = unname(labs_mod))

coh <- tab("module_coherence_per_mouse.csv")
coh_sum <- tab("module_coherence_summary.csv")
prof <- tab("attribution_profile_similarity_per_mouse.csv")
prim <- tab("prespecified_celltype_recurrence_summary.csv")
niche <- tab("prespecified_niche_association_per_mouse.csv")
niche_sum <- tab("prespecified_niche_association_summary.csv")

# a
coh[, `:=`(module_display = mod_factor(module), SampleID = factor(SampleID, levels = cond_levels))]
la <- coh_sum[, .(module_display = mod_factor(module), label = paste0("q = ", formatC(q_value_BH, format = "g", digits = 2)),
                  y = max(coh$mean_conditional_correlation) * 1.05)]
p_a <- mouse_dot_panel(coh, "module_display", "mean_conditional_correlation", cols, shp, labels = la) +
  labs(title = "Module coherence across mice",
       subtitle = "Within-module conditional gene correlation\n(points: mice; black: median and IQR)",
       x = NULL, y = "Mean conditional correlation", colour = "Condition", shape = "Condition") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# b
prof[, `:=`(module_display = mod_factor(module), SampleID = factor(SampleID, levels = cond_levels))]
p_b <- mouse_dot_panel(prof, "module_display", "spearman_rho", cols, shp, ylim = c(-0.35, 1)) +
  labs(title = "Attribution-profile similarity",
       subtitle = "Mouse versus pooled profile (Spearman rho)\n(points: mice; black: median and IQR)",
       x = NULL, y = "Spearman rho", colour = "Condition", shape = "Condition") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# c
p_c <- recurrence_panel(prim, labs_mod)

# d
niche <- niche[is.finite(target_minus_other_z)]
claims <- unlist(ic$niche_claims)
niche[, `:=`(claim = unname(claims[module]), SampleID = factor(SampleID, levels = cond_levels))]
ld <- niche_sum[, .(claim = unname(claims[module]),
                    label = paste0("n = ", n_eligible_mice, "; q = ", formatC(q_value_BH, format = "f", digits = 3)),
                    y = max(niche$target_minus_other_z) * 1.08)]
p_d <- mouse_dot_panel(niche, "claim", "target_minus_other_z", cols, shp, jitter = 0.08, bar_width = 0.12, size = 2,
                       labels = ld, expand_top = 0.18) +
  labs(title = "Target-niche enrichment",
       subtitle = "Target minus other tumor niches within mouse\n(scores standardized within mouse)",
       x = NULL, y = "Target - other niches (z-score)", colour = "Condition", shape = "Condition") +
  theme(axis.text.x = element_text(size = 6.2))

fig <- "FigS_insitucor_mouse"
save_panel(p_a, fig, "FigS_insitucor_mouse_a_module_coherence", 92, 82, root = root, paths = paths)
save_panel(p_b, fig, "FigS_insitucor_mouse_b_attribution_similarity", 92, 82, root = root, paths = paths)
save_panel(p_c, fig, "FigS_insitucor_mouse_c_celltype_recurrence", 105, 95, root = root, paths = paths)
save_panel(p_d, fig, "FigS_insitucor_mouse_d_niche_association", 105, 82, root = root, paths = paths)
# Rows are laid out separately so the long cell-type labels of c do not
# squeeze panel a; the shared legend sits under the second row.
tag <- function(p, t) p + labs(tag = t) + theme(plot.tag = element_text(size = 8, face = "bold"))
row1 <- tag(p_a, "a") + guides(colour = "none", shape = "none") | tag(p_b, "b") + guides(colour = "none", shape = "none")
row2 <- (tag(p_c, "c") | tag(p_d, "d")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
combined <- wrap_elements(full = row1) / wrap_elements(full = row2) + plot_layout(heights = c(1, 1.1))
save_panel(combined, fig, "FigS_insitucor_mouse", 183, 152, root = root, paths = paths)
save_source_data(coh, fig, "FigS_insitucor_mouse_a"); save_source_data(prof, fig, "FigS_insitucor_mouse_b")
save_source_data(prim, fig, "FigS_insitucor_mouse_c"); save_source_data(niche, fig, "FigS_insitucor_mouse_d")
message("Figure written (mouse level; not in the manuscript)")
