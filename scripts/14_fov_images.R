#!/usr/bin/env Rscript
# Stage 14 - images of single fields of view (FOV): cells drawn with their
# segmentation outlines, coloured by cell type or niche, with the positions of
# chosen transcripts on top (Fig. 3F, 4I-L, 6C, 6M, 7H-J).
#
# The panels are listed in config/fov_images.csv, one row per image:
#   panel, figure   file name and figure folder (results/figures/<figure>/<panel>)
#   sample, fov     the field: sample label and FOV number; or fov = top_niche,
#                   which takes the field with the largest share of cells of
#                   `niche` among the fields of at least fov_images$min_cells
#                   cells (the rule of the legacy script for its niche examples)
#   group_by        metadata column that colours the cells
#   focus           cell types (values of group_by, separated by ;) drawn in
#                   colour, all others in grey; empty = every value in colour
#   molecules       transcripts drawn as points (separated by ;)
#   molecule_colours  optional: one colour per transcript (separated by ;);
#                   empty or no such column = the default colours of Seurat
#   fov_source      why this field. The legacy scripts record the field of only
#                   a few published image panels; rows marked TO CONFIRM use the
#                   best documented candidate and have to be checked against
#                   the published panel by the authors.
#
# Modes:
#   select   which field `top_niche` picks for every niche, and the two best
#            candidates per niche; metadata only (cached)
#   draw     the images (loads the analysis object with its images: a 16 GB file, about 37 GB in memory)
# Unlike the other figures these images are drawn from the object itself: the
# cell outlines and transcript positions exist nowhere else.
# Ported from Rscripts/plotting_fov_images.R and the FOV block of
# Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R (Crop() of the
# slide image to the field, ImageDimPlot() with segmentation boundaries).
#
# Usage:
#   Rscript scripts/14_fov_images.R select
#   Rscript scripts/14_fov_images.R draw [panel ...]     (default: every panel of the manifest)

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "draw"
if (!mode %in% c("select", "draw")) stop("Usage: Rscript scripts/14_fov_images.R [select | draw [panel ...]]")
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "plotting.R", "fov_images.R")) source(file.path(root, "R", f))
params <- read_params(root); paths <- read_paths(root)
cfg <- params$fov_images; C <- params$descriptive$columns
out <- function(...) results_path("14_fov_images", ..., root = root, paths = paths)
man <- read_fov_manifest(file.path(root, "config", "fov_images.csv"))

if (mode == "select") {
  md <- cached_metadata(cfg$input, root = root, paths = paths)
  sel <- niche_field_candidates(md, sample_col = C$sample, fov_col = C$fov, niche_col = C$niche, min_cells = cfg$min_cells, n = 2L)
  dir.create(dirname(out("x")), recursive = TRUE, showWarnings = FALSE)
  fwrite(sel, out("fov_candidates_by_niche.csv"))
  print(sel[rank == 1L])
  message("Candidates written to ", out("fov_candidates_by_niche.csv"))
  quit(save = "no")
}

suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(ggplot2) })
todo <- if (length(args) > 1L) args[-1] else man$panel
if (length(bad <- setdiff(todo, man$panel))) stop("Not in config/fov_images.csv: ", paste(bad, collapse = ", "))
man <- man[panel %chin% todo]
obj <- read_frozen_rds(legacy_path(paths$inputs[[cfg$input]], paths))
md <- as.data.table(obj@meta.data, keep.rownames = "cell_key")
pal <- load_palettes(paths)
slides <- params$study$slides
slide_of <- function(sample) names(slides)[vapply(slides, function(s) sample %in% unlist(s), TRUE)]
if (length(miss <- setdiff(names(slides), Images(obj)))) stop("The object has no image named: ", paste(miss, collapse = ", "))
top <- niche_field_candidates(md, sample_col = C$sample, fov_col = C$fov, niche_col = C$niche, min_cells = cfg$min_cells, n = 1L)

drawn <- list()
for (i in seq_len(nrow(man))) {
  m <- man[i]
  if (m$fov == "top_niche") {
    pick <- top[niche == m$niche]
    if (!nrow(pick)) stop(m$panel, ": no field with at least ", cfg$min_cells, " cells holds niche ", m$niche)
    sample_i <- pick$sample; fov_i <- pick$fov
  } else { sample_i <- m$sample; fov_i <- as.integer(m$fov) }
  cells <- md[as.character(md[[C$sample]]) == sample_i & as.integer(md[[C$fov]]) == fov_i]
  if (!nrow(cells)) stop(m$panel, ": no cells in ", sample_i, " FOV ", fov_i)
  if (!m$group_by %in% names(md)) stop(m$panel, ": metadata lacks ", m$group_by)
  focus <- split_list(m$focus); mols <- split_list(m$molecules); mol_cols <- split_list(m$molecule_colours)
  if (length(mol_cols) && length(mol_cols) != length(mols)) stop(m$panel, ": molecule_colours needs one colour per transcript")
  values <- as.character(cells[[m$group_by]])
  if (length(miss <- setdiff(focus, unique(as.character(md[[m$group_by]]))))) stop(m$panel, ": not a value of ", m$group_by, ": ", paste(miss, collapse = ", "))
  cols <- fov_colours(pal, m$group_by, unique(values), levels(md[[m$group_by]]), focus, cfg$other_colour)
  # the colouring column: the focus values, everything else "Others"
  obj$fov_group <- factor(if (length(focus)) ifelse(as.character(obj@meta.data[[m$group_by]]) %in% focus,
                                                    as.character(obj@meta.data[[m$group_by]]), "Others")
                          else as.character(obj@meta.data[[m$group_by]]), levels = names(cols))
  key <- paste0("fov", gsub("[^A-Za-z0-9]", "", paste0(sample_i, fov_i)))
  if (!key %in% Images(obj)) {
    crop <- Crop(obj[[slide_of(sample_i)]], x = range(cells[[cfg$x_col]]), y = range(cells[[cfg$y_col]]), coords = "tissue")
    obj[[key]] <- crop
  }
  DefaultBoundary(obj[[key]]) <- "segmentation"
  img_cells <- Cells(obj[[key]])              # the cells the cut-out really holds (checked against the field below)
  if (length(miss <- setdiff(mols, rownames(obj[[cfg$assay]])))) stop(m$panel, ": transcripts absent: ", paste(miss, collapse = ", "))
  p <- ImageDimPlot(obj, fov = key, group.by = "fov_group", boundaries = "segmentation", cols = cols, dark.background = FALSE,
                    molecules = if (length(mols)) mols, mols.cols = if (length(mol_cols)) mol_cols,
                    mols.size = cfg$molecule_size, nmols = cfg$max_molecules, alpha = cfg$cell_alpha,
                    border.size = cfg$border_size, border.color = "black", axes = FALSE, coord.fixed = TRUE) +
    labs(title = NULL) + theme_fov(cfg$base_size, group_title = fov_legend_title(m$group_by))
  # a long key (every cell type) would leave no room for the image: such panels share one key in the figure
  if (length(cols) > cfg$legend_max_entries) p <- p + guides(fill = "none")
  save_panel(p, m$figure, m$panel, m$width_mm, m$height_mm, root = root, paths = paths)
  drawn[[i]] <- data.table(panel = m$panel, figure = m$figure, sample = sample_i, fov = fov_i, n_cells = nrow(cells),
                           n_cells_image = length(img_cells), n_cells_image_in_field = sum(img_cells %chin% cells$cell_key), group_by = m$group_by,
                           focus = m$focus, molecules = m$molecules, niche_requested = m$niche,
                           share_of_requested_niche = if (nzchar(m$niche)) mean(as.character(cells[[C$niche]]) == m$niche) else NA_real_,
                           fov_source = m$fov_source)
  message(sprintf("%s: %s FOV %d, %d cells", m$panel, sample_i, fov_i, nrow(cells)))
}
dir.create(dirname(out("x")), recursive = TRUE, showWarnings = FALSE)
log_file <- out("fov_images_drawn.csv")
old <- if (file.exists(log_file)) fread(log_file)[!panel %chin% man$panel] else NULL
fwrite(rbind(old, rbindlist(drawn), fill = TRUE), log_file)
write_run_log("14_fov_images", root = root, extra = list(panels = paste(man$panel, collapse = ","), Seurat = as.character(packageVersion("Seurat"))))
