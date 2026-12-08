#!/usr/bin/env Rscript
# Report whether this machine can run the pipeline: R version, memory, cores,
# and every required package (installed version and source). Installs nothing.
#
# Terminal:  cd <pipeline folder> && Rscript tools/check_environment.R
# RStudio:   setwd("<pipeline folder>"); source("tools/check_environment.R")
#
# Writes results/env/environment_<host>.txt (git-ignored).

required <- list(
  core = c("data.table", "yaml", "Matrix", "testthat", "withr", "R.utils"),
  analysis = c("Seurat", "SeuratObject", "sf", "dplyr", "edgeR", "limma", "dbscan", "BiocNeighbors",
               "spatstat.geom", "future", "future.apply", "slingshot", "mgcv", "igraph", "sna",
               "CellChat", "InSituCor"),
  figures = c("ggplot2", "patchwork", "pheatmap", "gtable", "scales", "RColorBrewer", "svglite", "ragg",
              "scattermore", "ggrepel"),
  optional = c("presto"),                # faster marker tests (stage 07 `markers`)
  # the upstream steps (scripts/01-06c; provenance, docs/UPSTREAM.md); not needed for the analyses
  upstream = c("harmony", "FastReseg", "fs", "scop")
)
minimum <- c(Seurat = "5.0.0", SeuratObject = "5.0.0", data.table = "1.14.0")

pkg_row <- function(p, group) {
  if (!requireNamespace(p, quietly = TRUE)) {
    return(data.frame(group = group, package = p, installed = "NO", version = "",
                      source = "", ok = FALSE))
  }
  d <- utils::packageDescription(p)
  src <- if (!is.null(d$RemoteType) && d$RemoteType == "github") {
    paste0("GitHub ", d$RemoteUsername, "/", d$RemoteRepo, "@", substr(d$RemoteSha, 1, 7))
  } else if (!is.null(d$biocViews)) "Bioconductor" else if (!is.null(d$Repository)) d$Repository else "local"
  v <- as.character(utils::packageVersion(p))
  ok <- !(p %in% names(minimum)) || utils::compareVersion(v, minimum[[p]]) >= 0
  data.frame(group = group, package = p, installed = "yes", version = v, source = src, ok = ok)
}
tab <- do.call(rbind, unlist(lapply(names(required), function(g)
  lapply(required[[g]], pkg_row, group = g)), recursive = FALSE))

mem_gb <- tryCatch({
  if (Sys.info()[["sysname"]] == "Darwin") {
    as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3
  } else {
    as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE))) / 1024^2
  }
}, error = function(e) NA_real_)

host <- Sys.info()[["nodename"]]
lines <- c(
  paste("host:", host),
  paste("os:", utils::sessionInfo()$running),
  paste("R:", R.version.string, if (getRversion() < "4.4.0") "(pipeline targets R >= 4.4)" else ""),
  paste("platform:", R.version$platform),
  sprintf("memory_GB: %.0f  (stages that load the 16 GB analysis object need a large-memory machine, such as the one that ran the R1 revision scripts; figure-only runs need much less)", mem_gb),
  paste("cores:", parallel::detectCores()),
  paste("library paths:", paste(.libPaths(), collapse = "; ")),
  "",
  utils::capture.output(print(tab, row.names = FALSE)),
  "",
  sprintf("missing or too old: %d of %d (upstream packages not counted)", sum(!tab$ok & tab$group != "upstream"), sum(tab$group != "upstream")),
  if (any(!tab$ok & tab$group != "upstream")) paste("  ", tab$package[!tab$ok & tab$group != "upstream"], collapse = "\n") else "  none",
  if (any(!tab$ok & tab$group == "upstream")) paste("upstream steps (scripts/01-06c) would also need:", paste(tab$package[!tab$ok & tab$group == "upstream"], collapse = ", ")) else ""
)

root <- tryCatch({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  d <- if (length(f)) dirname(normalizePath(f)) else file.path(getwd(), "tools")
  normalizePath(file.path(d, ".."))
}, error = function(e) getwd())
out_dir <- file.path(root, "results", "env")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- file.path(out_dir, paste0("environment_", host, ".txt"))
writeLines(lines, out)
cat(lines, sep = "\n")
cat("\nSaved:", out, "\n")
