#!/usr/bin/env Rscript
# NOT USED IN THE MANUSCRIPT. Mouse-level analysis: every tissue piece is taken as one animal, an
# assignment that could not be established with certainty (docs/ANALYSIS_NOTES.md, note 1). Kept
# for studies in which the animals are identified.
# Stage 09 - mouse-level pseudobulk analysis of individual genes.
#
#   fig6k_apoptosis  Bax, Bcl2, Casp3, Casp8, Fas in tumor cells (the genes of Fig. 6J)
#   tumor_immune     supplementary: 8 cytotoxicity/checkpoint genes in tumor cells
#   tcell_immune     supplementary: the same 8 genes in T cells
#
# For each cell scope, raw Updated_RNA counts are summed within each mouse
# (n = 17). Each analysis fits a 2 x 2 edgeR quasi-likelihood model
# (TMMwsp, robust dispersion/QL) and reports seven prespecified contrasts,
# with BH correction across the analysis's gene family. Sensitivity: HC3 OLS
# on mouse log2 CPM, leave-one-mouse-out refits, and (T cells) exclusion of
# the mice flagged for < 100 cells.
#
# Ported from Rscripts/figure6k_*_2026.R (R1 revision) without numerical
# changes; the Hallmark/UCell apoptosis add-on is dropped.
#
# Usage:
#   Rscript scripts/09_pseudobulk_genes.R               # loads the analysis object (~16 GB)
#   Rscript scripts/09_pseudobulk_genes.R --from-cache  # reuse saved pseudobulk matrices

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
from_cache <- "--from-cache" %in% args

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("metadata.R", "io.R", "pseudobulk.R", "models.R")) source(file.path(root, "R", f))

params <- read_params(root)
paths <- read_paths(root)
cfg <- params$pseudobulk_genes
cond_levels <- unlist(params$study$conditions)
out_root <- dirname(results_path("09_pseudobulk_genes", "x", root = root, paths = paths))
cache_file <- function(scope) results_path("09_pseudobulk_genes", "pseudobulk", paste0(scope, "_mouse_pseudobulk.rds"),
                                           root = root, paths = paths)

scopes <- unique(vapply(cfg$analyses, `[[`, "", "scope"))
genes_by_scope <- lapply(setNames(scopes, scopes), function(sc) {
  unique(unlist(lapply(Filter(function(a) a$scope == sc, cfg$analyses), `[[`, "genes")))
})

# ---------------------------------------------------------------------------
# 1. Pseudobulk matrices (one pass over the analysis object)
# ---------------------------------------------------------------------------
need_build <- !from_cache || !all(file.exists(vapply(scopes, cache_file, "")))
if (need_build) {
  suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
  obj_file <- legacy_path(paths$inputs$analysis_object, paths)
  obj <- read_frozen_rds(obj_file)
  if (!cfg$assay %in% Assays(obj)) stop(cfg$assay, " assay is absent")
  counts <- LayerData(obj[[cfg$assay]], layer = "counts")
  md <- as.data.table(obj@meta.data, keep.rownames = "cell_id")
  rm(obj); invisible(gc())

  filter_cols <- unique(unlist(lapply(cfg$cell_scopes, function(s) names(s$filter))))
  missing_md <- setdiff(c("SampleID", "fov", filter_cols), names(md))
  if (length(missing_md)) stop("Cell metadata lacks: ", paste(missing_md, collapse = ", "))
  md <- md[, c("cell_id", "SampleID", "fov", filter_cols), with = FALSE]
  md[, cell_index := .I]
  fov_map <- read_fov_map(root, cond_levels)
  join_mouse_ids(md, fov_map)

  for (sc in scopes) {
    flt <- cfg$cell_scopes[[sc]]$filter
    keep <- Reduce(`&`, lapply(names(flt), function(k) as.character(md[[k]]) == flt[[k]]))
    cells <- md[keep]
    if (!nrow(cells)) stop("No cells in scope '", sc, "'")
    manifest <- subset_manifest(cells, min_cells = cfg$min_cells, condition_levels = cond_levels,
                                expected_mice = data.table::uniqueN(fov_map$mouse_id),
                                on_low = cfg$cell_scopes[[sc]]$on_low)
    genes <- genes_by_scope[[sc]]
    absent <- setdiff(genes, rownames(counts))
    if (length(absent)) stop("Gene(s) absent from ", cfg$assay, ": ", paste(absent, collapse = ", "))
    message(sprintf("Aggregating %s cells (%d) into %d mice", sc, nrow(cells), nrow(manifest)))
    pb <- pseudobulk_counts(counts, cells$cell_index, cells$mouse_id, manifest$mouse_id)
    det <- detection_counts(counts, genes, cells$cell_index, cells$mouse_id, manifest$mouse_id)
    saveRDS(list(counts = pb, detection = det, manifest = manifest,
                 scope = sc, filter = flt, assay = cfg$assay), cache_file(sc), compress = TRUE)
    fwrite(manifest, file.path(dirname(cache_file(sc)), paste0(sc, "_sample_manifest.csv")))
  }
  rm(counts, md); invisible(gc())
}

# ---------------------------------------------------------------------------
# 2. Models per analysis
# ---------------------------------------------------------------------------
run_analysis <- function(name, a) {
  message("Analysis: ", name)
  dir <- file.path(out_root, name)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  pb <- readRDS(cache_file(a$scope))
  genes <- unlist(a$genes)
  counts <- pb$counts
  man <- pb$manifest
  man[, condition := factor(as.character(condition), levels = cond_levels)]
  if (!identical(colnames(counts), man$mouse_id)) stop("Pseudobulk columns do not match the manifest")

  design <- condition_design(man$condition, man$mouse_id, cond_levels)
  f <- fit_edger_ql(counts, design, required_genes = genes, samples = man)
  fwrite(data.table(gene = rownames(counts), retained_by_filterByExpr = f$keep,
                    in_gene_family = rownames(counts) %in% genes),
         file.path(dir, "gene_filter_manifest.csv"))

  contrasts <- ql_all_contrasts(f$fit, design, genes)
  fwrite(contrasts, file.path(dir, "edgeR_QL_contrasts.csv"))

  log_cpm <- cpm(f$y, log = TRUE, prior.count = 2, normalized.lib.sizes = TRUE)
  lin_cpm <- cpm(f$y, log = FALSE, normalized.lib.sizes = TRUE)
  expr <- rbindlist(lapply(genes, function(g) data.table(
    gene = g, mouse_id = man$mouse_id, condition = as.character(man$condition),
    tissue_id = man$tissue_id, tumor_spp1 = man$tumor_spp1, host_spp1 = man$host_spp1,
    n_cells = man$n_cells, pseudobulk_count = counts[g, ],
    log2_CPM = log_cpm[g, ], CPM = lin_cpm[g, ],
    mean_transcripts_per_cell = counts[g, ] / man$n_cells,
    detected_cells = pb$detection[g, ], detected_fraction = pb$detection[g, ] / man$n_cells
  )))
  fwrite(expr, file.path(dir, "expression_by_mouse.csv"))

  fwrite(data.table(mouse_id = man$mouse_id, condition = as.character(man$condition), n_cells = man$n_cells,
                    raw_library_size = f$y$samples$lib.size, TMMwsp_norm_factor = f$y$samples$norm.factors,
                    effective_library_size = f$y$samples$lib.size * f$y$samples$norm.factors),
         file.path(dir, "normalization_manifest.csv"))
  fwrite(man, file.path(dir, "sample_manifest.csv"))

  # Sensitivity 1: HC3 OLS on mouse log2 CPM (host marginal effect)
  hc3 <- rbindlist(lapply(genes, function(g) cbind(gene = g, contrast = cfg$primary_contrast,
                                                  hc3_contrast(expr[gene == g], "log2_CPM", "host_marginal"))))
  hc3[, q_HC3_BH_family := p.adjust(p_HC3, method = "BH")]
  fwrite(hc3, file.path(dir, "log2CPM_HC3_sensitivity.csv"))

  # Sensitivity 2: leave-one-mouse-out edgeR refits
  lomo <- leave_one_mouse_out(counts, man, genes, cfg$primary_contrast, cond_levels)
  fwrite(lomo, file.path(dir, "edgeR_leave_one_mouse_out.csv"))
  fwrite(summarize_lomo(lomo), file.path(dir, "edgeR_leave_one_mouse_out_summary.csv"))

  # Sensitivity 3: exclude mice flagged for low cell counts (if any)
  low <- which(man$low_cell_count_flag)
  if (length(low)) {
    keep <- setdiff(seq_len(nrow(man)), low)
    d2 <- condition_design(man$condition[keep], man$mouse_id[keep], cond_levels)
    f2 <- fit_edger_ql(counts[, keep, drop = FALSE], d2, required_genes = genes)
    ex <- ql_contrast(f2$fit, factorial_contrasts(d2)[, cfg$primary_contrast], cfg$primary_contrast, genes)
    ex[, `:=`(excluded_low_count_mice = paste(man$mouse_id[low], collapse = ";"),
              n_mice = length(keep), n_cells_excluded = sum(man$n_cells[low]))]
    fwrite(ex, file.path(dir, "edgeR_excluding_low_count_mice.csv"))
  }

  pc <- contrasts[contrast == cfg$primary_contrast, .(gene, logFC = round(logFC, 3), q = signif(q_BH_family, 3))]
  message(paste(capture.output(print(pc)), collapse = "\n"))
  invisible(contrasts)
}

for (nm in names(cfg$analyses)) run_analysis(nm, cfg$analyses[[nm]])

write_run_log("09_pseudobulk_genes", root = root, extra = list(
  mode = if (need_build) "built from analysis object" else "from cache",
  analyses = names(cfg$analyses),
  edgeR = as.character(packageVersion("edgeR")), limma = as.character(packageVersion("limma"))
))
message("Stage 09 complete: ", out_root)
