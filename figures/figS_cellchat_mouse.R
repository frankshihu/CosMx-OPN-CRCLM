#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Mouse-level support for the two focal CellChat
# findings (autocrine SPP1 among high-cycling cancer cells in niche T1; CCL
# signalling towards monocytes in niche T6).
# Reads stage-10 tables (results/10_cellchat/02_source_data/); no statistics
# here. Each point is one eligible mouse; recurrence is descriptive and is not
# a cell-level significance test.
# Ported from the mouse-level panel of
# Rscripts/cellchat_analysis_revision_figures_2026.R (layout unchanged; the
# "n/N mice detected" labels now come from the stage's recurrence table, and
# the jitter has a fixed seed).
#
# Usage: Rscript figures/figS_cellchat_mouse.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "plotting.R"))
params <- read_params(root); paths <- read_paths(root)

tab <- function(f) {
  p <- results_path("10_cellchat", "02_source_data", f, root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run scripts/10_cellchat.R first")
  fread(p)
}
support <- tab("mouse_level_claim_support.csv")
recur <- tab("claim_recurrence_summary.csv")
niches <- unique(recur$manuscript_niche)
if (!setequal(niches, unique(support$manuscript_niche))) stop("Support and recurrence tables name different niches")
support[, manuscript_niche := factor(manuscript_niche, levels = niches)]
recur[, `:=`(manuscript_niche = factor(manuscript_niche, levels = niches),
             label = sprintf("%d/%d mice detected", n_mice_detected, n_eligible_mice))]
niche_cols <- stats::setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7")[seq_along(niches)], niches)

p <- ggplot(support, aes(manuscript_niche, focal_fraction, colour = manuscript_niche)) +
  geom_hline(yintercept = 0, linewidth = 0.35, colour = "grey75") +
  geom_boxplot(width = 0.42, outlier.shape = NA, linewidth = 0.45, alpha = 0.12) +
  geom_point(position = position_jitter(width = 0.055, height = 0, seed = 1), size = 2.5, alpha = 0.9) +
  geom_text(data = recur, aes(manuscript_niche, Inf, label = label), inherit.aes = FALSE,
            vjust = 1.5, size = 3.2, family = pub_font()) +
  scale_colour_manual(values = niche_cols, guide = "none") +
  scale_x_discrete(labels = stats::setNames(sprintf("%s\n%s", recur$manuscript_niche, sub(" (High Cycling|from pre-specified senders)", ":\n\\1", recur$claim)),
                                            recur$manuscript_niche)) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0.04, 0.16))) +
  labs(x = NULL, y = "Fraction of predicted focal-pathway strength",
       title = "Mouse-level support for the focal CellChat findings",
       subtitle = "Each point is one eligible mouse; descriptive recurrence, not a cell-level significance test") +
  theme_classic(base_size = 10, base_family = pub_font()) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        axis.text.x = element_text(size = 8, colour = "black"), axis.text.y = element_text(colour = "black"),
        plot.margin = margin(8, 14, 8, 10))

save_panel(p, "FigS_cellchat_mouse", "FigS_cellchat_mouse", 163, 114, root = root, paths = paths)
save_source_data(support[order(manuscript_niche, BioRep_ID)], "FigS_cellchat_mouse", "FigS_cellchat_mouse_points")
save_source_data(recur[, !"label"], "FigS_cellchat_mouse", "FigS_cellchat_mouse_recurrence")
message("Figure written (mouse level; not in the manuscript)")
