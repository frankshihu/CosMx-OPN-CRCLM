# Shared set-up for the descriptive figure scripts (sourced, not run).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
for (f in c("io.R", "plotting.R", "plot_descriptive.R")) source(file.path(root, "R", f))   # io.R: fread_gz()
params <- read_params(root); paths <- read_paths(root)
cond_levels <- condition_labels(params)
fd <- params$figures$descriptive
pal <- load_palettes(paths)
col_l2 <- pal$color.l2[!is.na(names(pal$color.l2))]
col_niche <- name_palette(pal$color.niche, unlist(fd$niche_levels))
col_area <- unlist(fd$area_colours)[unlist(fd$area_levels)]
tn_set <- params$descriptive$tumor_nodules$figures_use          # "corrected"

#' Stage-07 proportion table.
prop_table <- function(file, set = tn_set) {
  p <- results_path("07_descriptive", "proportions", set, file, root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run: Rscript scripts/07_descriptive.R proportions")
  fread(p)
}

#' Stage-07 per-cell plotting table (read once per script).
cells_table <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      p <- results_path("07_descriptive", "embeddings", "cells_umap_spatial_expression.csv.gz", root = root, paths = paths)
      if (!file.exists(p)) stop("Missing ", p, " - run: Rscript scripts/07_descriptive.R embeddings")
      cache <<- fread_gz(p)
    }
    cache
  }
})

#' Stage-07 expression-summary table of one set (params descriptive$expression$sets).
expr_table <- function(set, cells = FALSE) {
  p <- results_path("07_descriptive", "expression", paste0(set, if (cells) "_cells.csv.gz" else ".csv"), root = root, paths = paths)
  if (!file.exists(p)) stop("Missing ", p, " - run: Rscript scripts/07_descriptive.R expression")
  if (cells) fread_gz(p) else fread(p)
}

#' Run the requested panels of a figure script.
run_panels <- function(panels, fig_number, args = commandArgs(trailingOnly = TRUE), default = names(panels)) {
  todo <- toupper(sub(paste0("^(Fig)?", fig_number), "", args, ignore.case = TRUE))
  todo <- todo[nzchar(todo)]
  if (!length(todo)) todo <- default
  if (length(bad <- setdiff(todo, names(panels)))) stop("Panel(s) not implemented: ", paste(bad, collapse = ", "))
  run_each(panels[todo], paste0("Fig. ", fig_number))
}

#' Draw panels one after the other. A panel whose input table does not exist
#' yet (error starting with "Missing ") is skipped with a message and the
#' others are still drawn; any other error stops the script.
run_each <- function(panels, label) {
  skipped <- character()
  for (k in names(panels)) {
    ok <- tryCatch({ panels[[k]](); TRUE }, error = function(e) {
      if (!startsWith(conditionMessage(e), "Missing ")) stop(e)
      message(label, " panel ", k, " SKIPPED: ", conditionMessage(e)); FALSE
    })
    if (ok) message(label, " panel ", k, " written") else skipped <- c(skipped, k)
  }
  if (length(skipped)) message(label, ": ", length(skipped), " panel(s) skipped because their tables do not exist yet: ",
                               paste(skipped, collapse = ", "))
  invisible(skipped)
}
