#!/usr/bin/env Rscript
# Mouse-level analysis (not used in the manuscript; docs/ANALYSIS_NOTES.md, note 1).
# Equivalence check: the pipeline's shared model functions (R/models.R) must
# reproduce the mouse-level apoptosis-gene results (an earlier Fig. 6K) in Integrated/21_Figure6K_apoptosis_mouse_revision_20260911
# from the cached 17-mouse tumor-cell pseudobulk matrix.
#
# Usage: Rscript tests/equivalence/test-fig6k-legacy.R
# Needs config/paths.yml (legacy_root). Reads legacy files only.
#
# Exact agreement is expected only with the package versions that produced
# the legacy results (edgeR 4.4.2 / limma 3.62.2 on R 4.4.3). With edgeR
# 4.0.16 the QL prior df came out different (19.4 vs 18.4), shifting F, P
# and CIs, while normalization and log2 CPM were identical.

suppressPackageStartupMessages({ library(data.table); library(edgeR); library(limma); library(testthat) })
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
source(file.path(root, "R", "models.R"))

paths <- read_paths(root)
run <- file.path(paths$legacy_root, "Integrated/21_Figure6K_apoptosis_mouse_revision_20260911")
genes <- c("Bax", "Bcl2", "Casp3", "Casp8", "Fas")
tol <- as.numeric(Sys.getenv("EQUIV_TOL", "1e-6"))

counts <- readRDS(file.path(run, "01_pseudobulk/tumor_mouse_Updated_RNA_pseudobulk_counts.rds"))
man <- fread(file.path(run, "02_source_data/sample_manifest.csv"))
man[, `:=`(mouse_id = BioRep_ID, condition = factor(SampleID, levels = CONDITION_LEVELS_DEFAULT))]
setorder(man, condition, Tissue_ID)
stopifnot(identical(colnames(counts), man$mouse_id))

legacy_ql <- fread(file.path(run, "02_source_data/Fig6K_edgeR_QL_contrasts.csv"))
legacy_hc3 <- fread(file.path(run, "02_source_data/Fig6K_log2CPM_HC3_sensitivity.csv"))
legacy_lomo <- fread(file.path(run, "02_source_data/Fig6K_edgeR_leave_one_mouse_out.csv"))
legacy_expr <- fread(file.path(run, "02_source_data/Fig6K_expression_by_mouse.csv"))

design <- condition_design(man$condition, man$mouse_id)
f <- fit_edger_ql(counts, design, required_genes = genes, samples = man)
new_ql <- ql_all_contrasts(f$fit, design, genes)

cmp <- merge(legacy_ql, new_ql, by = c("contrast", "gene"), suffixes = c(".old", ".new"))
log2cpm <- cpm(f$y, log = TRUE, prior.count = 2, normalized.lib.sizes = TRUE)[genes, ]
new_expr <- data.table(gene = rep(genes, each = ncol(log2cpm)), BioRep_ID = rep(colnames(log2cpm), length(genes)),
                       log2_CPM = as.vector(t(log2cpm)))
expr_cmp <- merge(legacy_expr[, .(gene, BioRep_ID, log2_CPM)], new_expr, by = c("gene", "BioRep_ID"))

d_expr <- merge(new_expr, man[, .(BioRep_ID, tumor_spp1, host_spp1)], by = "BioRep_ID")
new_hc3 <- rbindlist(lapply(genes, function(g) cbind(gene = g, hc3_contrast(d_expr[gene == g], "log2_CPM"))))
hc3_cmp <- merge(legacy_hc3, new_hc3, by = "gene")

new_lomo <- leave_one_mouse_out(counts, man, genes)
lomo_cmp <- merge(legacy_lomo, new_lomo, by.x = c("omitted_BioRep_ID", "gene"), by.y = c("omitted_mouse_id", "gene"),
                  suffixes = c(".old", ".new"))

rel <- function(a, b) max(abs(a - b) / pmax(abs(a), 1e-12))
report <- data.table(
  check = c("QL logFC", "QL PValue", "QL q (BH within the gene family)", "QL conf_low_95",
            "mouse log2 CPM", "HC3 estimate", "HC3 p", "LOMO logFC", "LOMO PValue"),
  n = c(rep(nrow(cmp), 4), nrow(expr_cmp), rep(nrow(hc3_cmp), 2), rep(nrow(lomo_cmp), 2)),
  max_rel_diff = c(rel(cmp$logFC.old, cmp$logFC.new), rel(cmp$PValue.old, cmp$PValue.new),
                   rel(cmp$q_BH_Fig6K_family, cmp$q_BH_family), rel(cmp$conf_low_95.old, cmp$conf_low_95.new),
                   rel(expr_cmp$log2_CPM.x, expr_cmp$log2_CPM.y),
                   rel(hc3_cmp$estimate_log2CPM, hc3_cmp$estimate), rel(hc3_cmp$p_HC3.x, hc3_cmp$p_HC3.y),
                   rel(lomo_cmp$logFC.old, lomo_cmp$logFC.new), rel(lomo_cmp$PValue.old, lomo_cmp$PValue.new))
)
report[, pass := max_rel_diff <= tol]
options(width = 200)
report_file <- results_path("equivalence", "fig6k_models_report.csv", root = root, paths = paths)
report[, `:=`(edgeR = as.character(packageVersion("edgeR")), R = as.character(getRversion()), run_at = format(Sys.time(), "%Y-%m-%d %H:%M"))]
fwrite(report, report_file)
print(report)
cat("Report saved:", report_file, "\n")
cat(sprintf("edgeR %s, limma %s, R %s; tolerance %g\n", packageVersion("edgeR"), packageVersion("limma"),
            getRversion(), tol))
expect_equal(nrow(cmp), 35L)
expect_equal(nrow(lomo_cmp), 85L)
if (!all(report$pass)) stop("Apoptosis-gene equivalence check failed") else cat("Apoptosis-gene equivalence check passed\n")
