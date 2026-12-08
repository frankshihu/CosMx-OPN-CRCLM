#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Supplementary figure "myeloid cells per mouse": the mouse as the unit for the
# myeloid findings of Fig. 5 (Reviewer 3, comment 2 and minor point 3).
#   a  monocytes, M1-like and M2-like macrophages as a share of the mouse's
#      tumor-nodule myeloid cells (stage 07; the per-mouse view of Fig. 5A)
#   b  each mouse summarised on the monocyte-to-macrophage pseudotime (stage 13
#      revised): the summaries of params figures$supplement$myeloid$summaries,
#      with the host effect of the 2 x 2 model (HC3 standard errors; stage 13)
#   c  each mouse's own distribution along pseudotime (bins as in Fig. 5G);
#      thin lines: mice, thick lines: mean of the mice of a condition
# Needs scripts/13_myeloid_trajectory.R (reproduce, diagnose <variant>, revised)
# run under the same design. No statistics here.
#
# Usage: Rscript figures/figS_myeloid_mouse.R
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R")); root <- pipeline_root(script_dir)
source(file.path(root, "figures", "supplement_common.R"))
FIG <- "FigS_myeloid_mouse"
my <- sup$myeloid
myeloid_types <- unlist(params$myeloid$labels)
type_order <- c(params$myeloid$root, setdiff(myeloid_types, params$myeloid$root))
# one dot per mouse, bar = mean of the mice of a condition
dots <- function(d, y, key = waiver()) ggplot(d, aes(condition, .data[[y]])) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
  geom_point(aes(colour = condition, shape = condition), size = 1.5, alpha = 0.9,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  scale_colour_manual(values = cond_cols, labels = key, drop = FALSE, name = NULL) +
  scale_shape_manual(values = cond_shapes, labels = key, drop = FALSE, name = NULL) +
  theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

# a
pm <- stage_table("07_descriptive", "per_mouse", "tumor_nodules_celltype.l2_fraction_by_mouse.csv")[celltype.l2 %chin% myeloid_types]
pm[, fraction_of_myeloid := n_cells / sum(n_cells), by = mouse_id]
pm[, `:=`(condition = factor(condition, levels = cond_levels), celltype = factor(celltype.l2, levels = type_order))]
p_a <- dots(pm, "fraction_of_myeloid", condition_key(pm)) + facet_wrap(~ celltype, nrow = 1) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Share of the mouse's\ntumor-nodule myeloid cells") + theme(legend.position = "bottom")
save_source_data(pm[, .(condition, mouse_id, celltype, n_cells, fraction_of_myeloid)], FIG, paste0(FIG, "_a"))

# b
r13 <- function(f) stage_table("13_myeloid_trajectory", "revised", f)
ms <- r13("mouse_summary.csv"); ms[, condition := factor(condition, levels = cond_levels)]
mod <- r13("mouse_level_models_HC3.csv")[effect == "host_marginal"]
set <- r13("settings.csv")
p_b <- lapply(names(my$summaries), function(v) {
  pct <- v %in% unlist(my$percent)
  m <- mod[response == v]
  if (nrow(m) != 1L) stop("No host-effect model for ", v)
  est <- if (pct) sprintf("%+.0f points", 100 * m$estimate) else sprintf("%+.2f", m$estimate)
  dots(ms, v) + guides(colour = "none", shape = "none") +
    scale_y_continuous(labels = if (pct) scales::percent else waiver(), expand = expansion(mult = c(0.06, 0.1))) +
    labs(x = NULL, y = my$summaries[[v]], subtitle = sprintf("Host KO - WT: %s\n%s", est, format_p(m$p_HC3))) +
    theme(plot.subtitle = element_text(size = 6))
})
save_source_data(ms, FIG, paste0(FIG, "_b_points")); save_source_data(mod, FIG, paste0(FIG, "_b_models"))

# c
wb <- r13("pseudotime_bins_within_mouse.csv"); mm <- r13("pseudotime_bins_condition_mean_of_mice.csv")
wb[, condition := factor(condition, levels = cond_levels)]; mm[, condition := factor(condition, levels = cond_levels)]
p_c <- ggplot(mm, aes(bin_index, mean_fraction, colour = condition)) +
  geom_line(data = wb, aes(bin_index, fraction, group = mouse_id), linewidth = 0.2, alpha = 0.4) +
  geom_line(linewidth = 0.7) + scale_colour_manual(values = cond_cols, guide = "none") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(x = "Pseudotime (bin)", y = "Share of the mouse's myeloid cells") + theme_pub()
save_source_data(wb, FIG, paste0(FIG, "_c"))

row2 <- block(wrap_plots(p_b, nrow = 1), "b") + block(p_c, "c") + plot_layout(widths = c(1, 1.05))
fig <- block(p_a, "a") / row2 + plot_layout(heights = c(1.05, 1))
save_panel(fig, FIG, FIG, 183, 130, root = root, paths = paths)
message("Supplementary figure written: ", FIG, " (pseudotime: ", set[item == "variant", value], "; early = at or below ",
        set[item == "early_pseudotime_cutoff", value], ")")
