#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Supplementary figure "IFN-response module": the spatially correlated gene
# modules and their replication in individual mice (Reviewer 3, comment 5).
#   a  pooled InSituCor result: involvement of each cell type in each module
#      (exploratory; all mice pooled; pheatmap defaults as published)
#   b  module coherence within each mouse (Wilcoxon against 0, BH over modules)
#   c  the two leading cell types of the pooled result, in each mouse's top
#      three (fraction of mice, 95% Wilson interval)
#   d  module score in the target niche against the other tumor niches, within
#      mouse (Wilcoxon against 0, BH over the two prespecified tests)
# Reads stage-12 tables (results/12_insitucor/02_source_data/); no statistics here.
#
# Usage: Rscript figures/figS_ifn_module.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "supplement_common.R"))
source(file.path(root, "R", "plot_insitucor.R"))
FIG <- "FigS_ifn_module"
ic <- params$figures$insitucor
labs_mod <- unlist(ic$module_labels)
tab <- function(f) read_insitucor_table(f, root, paths)
mod_factor <- function(m) factor(labs_mod[m], levels = unname(labs_mod))
plain <- function(p) p + labs(title = NULL, subtitle = NULL)

# a
inv <- tab("pooled_celltype_involvement.csv")
p_a <- pooled_heatmap(long_to_matrix(inv, "module", "celltype", "involvement"), c("blue", "red"), legend_title = "Involvement", main = NA)
save_source_data(inv, FIG, paste0(FIG, "_a"))

# b
coh <- tab("module_coherence_per_mouse.csv"); coh_sum <- tab("module_coherence_summary.csv")
coh[, `:=`(module_display = mod_factor(module), SampleID = factor(SampleID, levels = cond_levels))]
key <- condition_key(unique(coh[, .(mouse_id = BioRep_ID, condition = SampleID)]))
lb <- coh_sum[, .(module_display = mod_factor(module), label = sub(" ([0-9.]+)$", "\n\\1", format_p(q_value_BH, "q")),
                  y = max(coh$mean_conditional_correlation) * 1.05)]
p_b <- plain(mouse_dot_panel(coh, "module_display", "mean_conditional_correlation", cond_cols, cond_shapes, labels = lb, expand_top = 0.24) +
  labs(x = NULL, y = "Mean conditional correlation\nwithin the module", colour = NULL, shape = NULL) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none"))
save_source_data(coh, FIG, paste0(FIG, "_b"))

# c
prim <- tab("prespecified_celltype_recurrence_summary.csv")
p_c <- plain(recurrence_panel(prim, labs_mod)) + coord_cartesian(clip = "off") +
  scale_y_discrete(labels = function(x) sub(" \\| ", "\n", x)) +            # cell type over its module
  theme(plot.margin = margin(4, 12, 4, 5), axis.text.y = element_text(lineheight = 0.9))
save_source_data(prim, FIG, paste0(FIG, "_c"))

# d
niche <- tab("prespecified_niche_association_per_mouse.csv")[is.finite(target_minus_other_z)]
niche_sum <- tab("prespecified_niche_association_summary.csv")
claims <- unlist(sup$niche_claims)
niche[, `:=`(claim = factor(claims[module], levels = claims), SampleID = factor(SampleID, levels = cond_levels))]
ld <- niche_sum[, .(claim = factor(claims[module], levels = claims), label = paste0("n = ", n_eligible_mice, "\n", format_p(q_value_BH, "q")),
                    y = max(niche$target_minus_other_z) * 1.08)]
p_d <- plain(mouse_dot_panel(niche, "claim", "target_minus_other_z", cond_cols, cond_shapes, jitter = 0.08, bar_width = 0.12, size = 1.8,
                             labels = ld, expand_top = 0.18, cond_labels = key) +
  labs(x = NULL, y = "Target niche - other tumor niches\n(module score, z within mouse)", colour = NULL, shape = NULL) +
  theme(axis.text.x = element_text(size = 6.2), legend.position = "bottom") + guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)))
save_source_data(niche, FIG, paste0(FIG, "_d"))

row2 <- block(p_b, "b") + block(p_c, "c") + block(p_d, "d") + plot_layout(widths = c(1, 1.35, 0.9))
fig <- block(p_a, "a") / row2 + plot_layout(heights = c(1.45, 1))
save_panel(fig, FIG, FIG, 183, 220, root = root, paths = paths)
message("Supplementary figure written: ", FIG, " (", n_mice, " mice)")
