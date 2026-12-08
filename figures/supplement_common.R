# Shared set-up for the composite supplementary figures (sourced, not run):
# figS_niches.R, figS_cellchat.R, figS_myeloid_mouse.R, figS_mouse_support.R
# and figS_ifn_module.R (supporting figures drafted during the revision; not in the manuscript).
# One condition palette for all of them: the manuscript's own (color.sample of
# the saved palette, as in the main figures), with one shape per condition.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
for (f in c("plotting.R", "plot_descriptive.R", "io.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
sup <- params$figures$supplement
cond_levels <- condition_labels(params)
pal <- load_palettes(paths)
cond_cols <- name_palette(pal$color.sample, cond_levels)[cond_levels]
cond_shapes <- unlist(sup$condition_shapes)[cond_levels]
col_l2 <- pal$color.l2[!is.na(names(pal$color.l2))]
n_mice <- uniqueN(fread(design_file("fov_map.csv", root))$mouse_id)

#' Stage table under the active design's results folder.
stage_table <- function(...) {
  p <- results_path(..., root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run its stage first (see run_design.sh)")
  if (grepl("\\.gz$", p)) fread_gz(p) else fread(p)
}

#' A panel of the composite figure: a plot, or a row of plots, with its letter
#' (bold, lower case) at the top left.
block <- function(p, letter) {
  if (!inherits(p, "wrapped_patch")) p <- wrap_elements(plot = p)       # `plot`: the letter gets its own space
  p + labs(tag = letter) + theme(plot.tag = element_text(size = 9, face = "bold", family = pub_font()))
}

#' Conditions as "WTt-WTm (n = 3)" for legends; `mice`: one or more rows per
#' mouse with mouse_id and condition.
condition_key <- function(mice) {
  n <- mice[, .(n = uniqueN(mouse_id)), by = condition]
  setNames(sprintf("%s (n = %d)", cond_levels, n$n[match(cond_levels, n$condition)]), cond_levels)
}

#' "p = 0.012", "p = 0.0006", "p < 0.0001" (any symbol in place of p).
format_p <- function(p, symbol = "p") {
  ifelse(p < 1e-4, paste(symbol, "< 0.0001"), paste(symbol, "=", ifelse(p < 0.001, sprintf("%.4f", p), sprintf("%.3f", p))))
}
