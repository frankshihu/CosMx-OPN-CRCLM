# Helpers for stage 14 (images of single fields of view).
# Functions only: sourcing this file has no side effects.

#' "a;b; c" -> c("a", "b", "c"); empty or NA -> character(0).
split_list <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(trimws(x))) return(character())
  trimws(strsplit(x, ";", fixed = TRUE)[[1]])
}

#' The image manifest (config/fov_images.csv), checked.
read_fov_manifest <- function(file) {
  m <- data.table::fread(file, colClasses = "character", na.strings = NULL)
  need <- c("panel", "figure", "sample", "fov", "niche", "group_by", "focus", "molecules", "width_mm", "height_mm", "fov_source")
  if (length(miss <- setdiff(need, names(m)))) stop("fov_images.csv lacks: ", paste(miss, collapse = ", "))
  if (anyDuplicated(m$panel)) stop("fov_images.csv: duplicated panel ", paste(unique(m$panel[duplicated(m$panel)]), collapse = ", "))
  bad <- m$fov != "top_niche" & (!grepl("^[0-9]+$", m$fov) | !nzchar(m$sample))
  if (any(bad)) stop("fov_images.csv: `fov` must be a number with a sample, or top_niche: ", paste(m$panel[bad], collapse = ", "))
  if (any(m$fov == "top_niche" & !nzchar(m$niche))) stop("fov_images.csv: top_niche needs a niche")
  if (!"molecule_colours" %in% names(m)) m[, molecule_colours := ""]
  m[, `:=`(width_mm = as.numeric(width_mm), height_mm = as.numeric(height_mm))]
  m[]
}

#' Fields of view ranked by their share of cells of each niche: for every
#' niche, the `n` fields (sample + FOV) with the largest share among the fields
#' of at least `min_cells` cells; ties go to the field with more cells.
niche_field_candidates <- function(md, sample_col, fov_col, niche_col, min_cells = 0L, n = 2L) {
  d <- data.table::data.table(sample = as.character(md[[sample_col]]), fov = as.integer(md[[fov_col]]), niche = as.character(md[[niche_col]]))
  tot <- d[, .(n_cells = .N), by = .(sample, fov)][n_cells >= min_cells]
  x <- d[, .(n_niche = .N), by = .(sample, fov, niche)][tot, on = c("sample", "fov"), nomatch = 0L]
  x[, share := n_niche / n_cells]
  data.table::setorder(x, niche, -share, -n_cells, sample, fov)
  x[, rank := seq_len(.N), by = niche]
  x[rank <= n][]
}

#' Colours of the values shown in one image: the palette of the column, limited
#' to the values present; with `focus`, those values keep their colour and all
#' others are grey ("Others", drawn first).
fov_colours <- function(pal, group_by, present, all_levels, focus = character(), other_colour = "grey85") {
  base <- switch(group_by, celltype.l1 = pal$color.l1, celltype.l2 = pal$color.l2, celltype.l3 = pal$color.l3,
                 ClusterID = pal$color.clust, SampleID = pal$color.sample, NicheID = pal$color.niche,
                 stop("No palette for ", group_by))
  if (is.null(names(base))) {                                   # saved without names: in the order of the column's levels
    if (is.null(all_levels)) stop("Palette of ", group_by, " has no names and the column is not a factor")
    names(base) <- all_levels[seq_along(base)]
  }
  show <- if (length(focus)) focus else intersect(c(all_levels, setdiff(present, all_levels)), present)
  if (length(miss <- setdiff(show, names(base)))) stop("No colour for: ", paste(miss, collapse = ", "))
  c(if (length(focus)) stats::setNames(other_colour, "Others"), base[show])
}

fov_legend_title <- function(group_by) {
  if (group_by == "NicheID") "Niche" else if (grepl("^celltype", group_by)) "Cell type" else group_by
}

#' Bare image theme: no axes, small legend keys under the image (so the image
#' keeps the width of the panel).
theme_fov <- function(base_size = 6, group_title = NULL) {
  list(ggplot2::guides(fill = ggplot2::guide_legend(title = group_title, override.aes = list(size = 2), ncol = 4, byrow = TRUE),
                       colour = ggplot2::guide_legend(ncol = 4, byrow = TRUE)),
       ggplot2::theme(text = ggplot2::element_text(size = base_size, family = pub_font()),
                      legend.position = "bottom", legend.box = "vertical", legend.margin = ggplot2::margin(0, 0, 0, 0),
                      legend.box.spacing = grid::unit(1, "mm"), legend.spacing.y = grid::unit(0.5, "mm"),
                      legend.key.size = grid::unit(2.5, "mm"), legend.text = ggplot2::element_text(size = base_size),
                      legend.title = ggplot2::element_text(size = base_size + 0.5),
                      axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                      axis.line = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                      plot.background = ggplot2::element_rect(fill = "white", colour = NA)))
}
