#!/usr/bin/env Rscript
# Mouse-level analysis (not used in the manuscript; docs/ANALYSIS_NOTES.md, note 1).
# Equivalence check for stage 09: pipeline outputs in results/09_pseudobulk_genes
# must reproduce the R1 revision results in
#   Integrated/21_Figure6K_apoptosis_mouse_revision_20260911        (fig6k_apoptosis)
#   Integrated/22_Figure6K_immune_genes_mouse_revision_20260911     (tumor_immune)
#   Integrated/23_Figure6K_immune_genes_Tcell_mouse_revision_20260911 (tcell_immune)
#
# Run after: Rscript scripts/09_pseudobulk_genes.R
# Usage:     Rscript tests/equivalence/test-stage09-legacy.R
# Exact agreement (tolerance 1e-6) is expected with edgeR 4.4.2 / limma 3.62.2.

suppressPackageStartupMessages({ library(data.table) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
paths <- read_paths(root)
tol <- as.numeric(Sys.getenv("EQUIV_TOL", "1e-6"))
new_root <- dirname(results_path("09_pseudobulk_genes", "x", root = root, paths = paths))
leg <- function(...) file.path(paths$legacy_root, "Integrated", ...)

legacy <- list(
  fig6k_apoptosis = list(dir = "21_Figure6K_apoptosis_mouse_revision_20260911", prefix = "Fig6K_",
                         q = "q_BH_Fig6K_family", pb = "tumor_mouse_Updated_RNA_pseudobulk_counts.rds", scope = "tumor"),
  tumor_immune = list(dir = "22_Figure6K_immune_genes_mouse_revision_20260911", prefix = "immune_gene_",
                      q = "q_BH_requested_family", pb = NULL, scope = "tumor"),
  tcell_immune = list(dir = "23_Figure6K_immune_genes_Tcell_mouse_revision_20260911", prefix = "Tcell_immune_gene_",
                      q = "q_BH_requested_family", pb = "Tcell_mouse_Updated_RNA_pseudobulk_counts.rds", scope = "tcell")
)

rel <- function(a, b) if (!length(a)) NA_real_ else max(abs(a - b) / pmax(abs(a), 1e-12))
rows <- list()
add <- function(analysis, check, n, d) rows[[length(rows) + 1L]] <<- data.table(analysis, check, n, max_rel_diff = d)

for (nm in names(legacy)) {
  L <- legacy[[nm]]
  src <- leg(L$dir, "02_source_data")
  nd <- file.path(new_root, nm)
  if (!dir.exists(nd)) stop("Missing pipeline output: ", nd, " (run scripts/09_pseudobulk_genes.R first)")

  if (!is.null(L$pb)) {
    old_pb <- readRDS(leg(L$dir, "01_pseudobulk", L$pb))
    new_pb <- readRDS(file.path(new_root, "pseudobulk", paste0(L$scope, "_mouse_pseudobulk.rds")))$counts
    same_dims <- identical(dim(old_pb), dim(new_pb)) && identical(dimnames(old_pb), dimnames(new_pb))
    add(nm, "pseudobulk matrix (dims + names identical)", length(old_pb), if (same_dims) 0 else Inf)
    if (same_dims) add(nm, "pseudobulk matrix counts", length(old_pb), rel(as.numeric(old_pb), as.numeric(new_pb)))
  }

  oq <- fread(file.path(src, paste0(L$prefix, "edgeR_QL_contrasts.csv")))
  nq <- fread(file.path(nd, "edgeR_QL_contrasts.csv"))
  m <- merge(oq, nq, by = c("contrast", "gene"), suffixes = c(".old", ".new"))
  add(nm, "QL rows matched", nrow(oq), if (nrow(m) == nrow(oq) && nrow(m) == nrow(nq)) 0 else Inf)
  add(nm, "QL logFC", nrow(m), rel(m$logFC.old, m$logFC.new))
  add(nm, "QL PValue", nrow(m), rel(m$PValue.old, m$PValue.new))
  add(nm, "QL q (family BH)", nrow(m), rel(m[[L$q]], m$q_BH_family))
  add(nm, "QL FDR_panelwide", nrow(m), rel(m$FDR_panelwide.old, m$FDR_panelwide.new))

  oe <- fread(file.path(src, paste0(L$prefix, "expression_by_mouse.csv")))
  ne <- fread(file.path(nd, "expression_by_mouse.csv"))
  me <- merge(oe[, .(gene, mouse_id = BioRep_ID, log2_CPM)], ne[, .(gene, mouse_id, log2_CPM)], by = c("gene", "mouse_id"))
  add(nm, "mouse log2 CPM", nrow(me), rel(me$log2_CPM.x, me$log2_CPM.y))

  oh <- fread(file.path(src, paste0(L$prefix, "log2CPM_HC3_sensitivity.csv")))
  nh <- fread(file.path(nd, "log2CPM_HC3_sensitivity.csv"))
  mh <- merge(oh, nh, by = "gene")
  add(nm, "HC3 estimate", nrow(mh), rel(mh$estimate_log2CPM, mh$estimate))
  add(nm, "HC3 p", nrow(mh), rel(mh$p_HC3.x, mh$p_HC3.y))

  ol <- fread(file.path(src, paste0(L$prefix, "edgeR_leave_one_mouse_out.csv")))
  nl <- fread(file.path(nd, "edgeR_leave_one_mouse_out.csv"))
  ml <- merge(ol, nl, by.x = c("omitted_BioRep_ID", "gene"), by.y = c("omitted_mouse_id", "gene"))
  add(nm, "LOMO logFC", nrow(ml), rel(ml$logFC.x, ml$logFC.y))
  add(nm, "LOMO PValue", nrow(ml), rel(ml$PValue.x, ml$PValue.y))

  ox_f <- file.path(src, paste0(L$prefix, "edgeR_excluding_low_count_mice.csv"))
  if (file.exists(ox_f)) {
    mx <- merge(fread(ox_f), fread(file.path(nd, "edgeR_excluding_low_count_mice.csv")), by = "gene")
    add(nm, "low-count exclusion logFC", nrow(mx), rel(mx$logFC.x, mx$logFC.y))
    add(nm, "low-count exclusion PValue", nrow(mx), rel(mx$PValue.x, mx$PValue.y))
  }
}

report <- rbindlist(rows)
report[, pass := !is.na(max_rel_diff) & max_rel_diff <= tol]
options(width = 200)
report_file <- results_path("equivalence", "stage09_report.csv", root = root, paths = paths)
report[, `:=`(edgeR = as.character(packageVersion("edgeR")), R = as.character(getRversion()), run_at = format(Sys.time(), "%Y-%m-%d %H:%M"))]
fwrite(report, report_file)
print(report, nrows = 200)
cat("Report saved:", report_file, "\n")
cat(sprintf("edgeR %s, limma %s, R %s; tolerance %g\n",
            packageVersion("edgeR"), packageVersion("limma"), getRversion(), tol))
if (!all(report$pass)) stop("Stage 09 equivalence check failed") else cat("Stage 09 equivalence check passed\n")
