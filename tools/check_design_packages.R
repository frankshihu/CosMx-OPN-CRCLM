#!/usr/bin/env Rscript
# Check that this R can run the steps of run_design.sh.
#
# Usage: Rscript tools/check_design_packages.R [step ...]   (default: all steps)
# Prints the R version, its libraries and, per step, every required package
# that is not installed or does not load. A step with a problem is reported on
# a line "SKIPSTEP <step>", which run_design.sh reads to leave that step out.
# Exit status 1 if the packages every step needs (data.table, yaml) are
# unusable; 0 otherwise. Installs nothing.

needs <- list(
  "00"  = c("data.table", "yaml"),
  "08"  = character(0),
  "07"  = c("Seurat", "SeuratObject", "dplyr"),
  "16"  = c("Seurat", "SeuratObject", "dbscan", "R.utils"),      # R.utils: fread() of .csv.gz
  "09"  = c("Matrix", "Seurat", "SeuratObject", "edgeR", "limma"),
  "11"  = c("dbscan", "future", "future.apply"),
  "12"  = c("InSituCor", "Matrix", "spatstat.geom"),
  "10"  = c("CellChat", "presto", "BiocNeighbors", "Matrix", "Seurat", "SeuratObject"),   # presto: CellChat's fast Wilcoxon test
  "13"  = c("Matrix", "Seurat", "SeuratObject", "slingshot", "igraph", "dbscan", "mgcv", "R.utils"),
  "fig" = c("ggplot2", "patchwork", "scales", "pheatmap", "gtable", "RColorBrewer", "R.utils")
)
core <- c("data.table", "yaml")

steps <- commandArgs(trailingOnly = TRUE)
if (!length(steps)) steps <- names(needs)
unknown <- setdiff(steps, names(needs))
if (length(unknown)) stop("Unknown step(s): ", paste(unknown, collapse = ", "))

state_of <- function(p) {
  if (!nzchar(system.file(package = p))) return("not installed")
  e <- tryCatch({ loadNamespace(p); "" }, error = function(e) conditionMessage(e))
  if (!nzchar(e)) return("ok")
  paste("installed but does not load:", substr(paste(strsplit(e, "[[:space:]]+")[[1]], collapse = " "), 1, 300))
}
pkgs <- unique(c(core, unlist(needs[steps])))
state <- vapply(pkgs, state_of, "")

cat("  R:", R.version.string, "|", R.version$platform, "\n")
cat("  home:", R.home(), "\n")
for (l in .libPaths()) cat("  library:", l, "(", length(list.files(l)), "packages )\n")
bad <- state[state != "ok"]
if (!length(bad)) {
  cat("  all", length(pkgs), "required packages load\n")
} else {
  for (p in names(bad)) cat("  PROBLEM", p, "-", bad[[p]], "\n")
  for (s in steps) {
    b <- intersect(unique(c(core, needs[[s]])), names(bad))
    if (length(b)) cat("SKIPSTEP", s, paste0("(", paste(b, collapse = ", "), ")"), "\n")
  }
}
quit(status = as.integer(any(core %in% names(bad))))
