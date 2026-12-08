#!/usr/bin/env Rscript
# Check that the panel `fig7.R K_submitted` (file Fig7K_submitted) shows the result of the submitted InSituCor
# run, unchanged: the table behind the panel against the deposited result
# object (paths.yml inputs$insitucor_result; the object saved on 2 Feb 2026 by
# the submitted analysis).
#
# Run after: Rscript scripts/12_insitucor.R pooled_tables ; Rscript figures/fig7.R K_submitted
# Usage:     Rscript tests/equivalence/test-fig7k-source.R
# Exit status 1 if a check fails.

suppressPackageStartupMessages({ library(data.table); library(Matrix) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "io.R"))
params <- read_params(root); paths <- read_paths(root)
m <- params$figures$insitucor$fig7K_module
f_obj <- legacy_path(paths$inputs$insitucor_result, paths)
f_tab <- results_path("12_insitucor", "02_source_data", "pooled_attribution_all_modules.csv", root = root, paths = paths)
f_src <- results_path("figures", "Fig7", "Fig7K_submitted_source_data.csv", root = root, paths = paths)
for (f in c(f_obj, f_tab)) if (!file.exists(f)) stop("Missing ", f)
res <- read_frozen_rds(f_obj)
A <- as.matrix(res$attributionmats[[m]])
tab <- fread(f_tab)[module == m]
ok <- TRUE
say <- function(what, pass, detail = "") { ok <<- ok && pass; cat(sprintf("[%s] %s%s\n", if (pass) "PASS" else "FAIL", what, if (nzchar(detail)) paste0("\n         ", detail) else "")) }
say("the result object holds the module of Fig. 7K", !is.null(res$attributionmats[[m]]),
    sprintf("%s: %d cell types x %d genes; object saved %s; %d modules in the object", m, nrow(A), ncol(A),
            format(file.info(f_obj)$mtime, "%d %b %Y"), length(res$attributionmats)))
v <- A[cbind(match(tab$celltype, rownames(A)), match(tab$gene, colnames(A)))]
say("table behind the panel = matrix of the result object", nrow(tab) == length(A) && !anyNA(v) && isTRUE(all.equal(v, tab$attribution, tolerance = 1e-12)),
    sprintf("%d values, range %.3f to %.3f", length(v), min(v), max(v)))
if (file.exists(f_src)) {
  s <- fread(f_src)
  say("source data of the panel = the same values", nrow(s) == nrow(tab) &&
        isTRUE(all.equal(s[order(celltype, gene), attribution], tab[order(celltype, gene), attribution], tolerance = 1e-12)))
} else cat("[SKIPPED] source data of the panel: run figures/fig7.R K_submitted\n")
say("values are correlations (between -1 and 1), not z-scores", all(abs(v) <= 1))
inv <- res$celltypeinvolvement[m, ]
say("cell-type involvement = the largest value of the cell type over the genes", isTRUE(all.equal(unname(inv[rownames(A)]), unname(apply(A, 1, max)))),
    paste(sprintf("%s %.2f", names(sort(inv, decreasing = TRUE))[1:4], sort(inv, decreasing = TRUE)[1:4]), collapse = "; "))
cat(if (ok) "\nAll checks passed: the panel Fig7K_submitted (fig7.R K_submitted) is the submitted result.\n" else "\nA check FAILED.\n")
if (!ok) quit(status = 1)
