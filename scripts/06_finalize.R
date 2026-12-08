#!/usr/bin/env Rscript
# Upstream step 06 - the final integrated object, the tumor object and the
# analysis object (PROVENANCE: not re-run for the release; the last part is
# RECONSTRUCTED).
#
#   1. joins the label tables of the tumor and liver compartments (step 05) to the
#      integrated object (step 04): celltype.l1, celltype.l2, Area_N_T, Sub_Cluter;
#   2. ClusterID = clusters at resolution 0.6 with four small clusters merged;
#      NicheID = AtoMx niches named T1-T8 (tumor) and L1-L2 (liver);
#   3. keeps the cells that passed AtoMx QC (qcCellsPassed)
#      -> integrated_final.rds  (post_fastreseg_integrated_final_revised.rds);
#   4. the tumor object: cells of the tumor and the interface outside niches L1-L2
#      whose cell type agrees with their cluster (true_celltype), B cells removed
#      -> tumor_object.rds  (Tumor_integrated_filtered_09_16_25.rds, the object of
#      the co-localization, CellChat and niche analyses);
#      and the cancer cells of the main tumor clusters
#      -> cancer_cells.rds  (Tumor_filtered_09_16_25.rds; not used by the figures);
#   5. the analysis object: the final integrated object with celltype.l3 (the five
#      cancer-cell types joined) and 41 metadata columns removed -> analysis_object.rds
#      (Full_dataset_for_figure_plotting.rds, the entry point of scripts/07-16).
#
# Ported from Rscripts/Liver_ingegrated_post_FastReseg_08_17_25.R (parts 1-4) and
# the first lines of Rscripts/Full_dataset_ingegrated_figure_plotting_09_12_25.R
# (part 5). RECONSTRUCTED: no saved script creates Full_dataset_for_figure_plotting.rds;
# the figure script reads it, adds celltype.l3 and saves it again. Compared with the
# final integrated object it has the same cells and values, celltype.l3, and 41
# metadata columns fewer (QC flags, AtoMx fields, earlier clusterings, FastReseg
# fields; listed in config/upstream.yml). tools/verify_upstream_lineage.R checks this.
# Left out: plots, images and the exploratory analyses that follow in the scripts.
#
# Usage:
#   Rscript scripts/06_finalize.R --check
#   Rscript scripts/06_finalize.R                      the deposited label tables (default)
#   Rscript scripts/06_finalize.R --recompute-labels   the label tables of step 05
#   Rscript scripts/06_finalize.R --from-legacy        start from the existing integrated object

script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "R", "config.R"))
root <- pipeline_root(script_dir)
for (f in c("io.R", "upstream.R")) source(file.path(root, "R", f))
opt <- upstream_args()
paths <- read_paths(root)
u <- upstream_settings(root)
s <- u$finalize
step <- "06_finalize"
files <- c(integrated = if (opt$from_legacy) legacy_path(u$legacy_objects$integrated, paths, must_exist = FALSE) else
             results_path("upstream", "04_integrate", "integrated.rds", root = root, paths = paths))
for (comp in c("tumor", "liver")) {
  files[[paste0(comp, "_labels")]] <- if (opt$recompute_labels) results_path("upstream", "05_annotate", paste0(comp, "_labels.rds"), root = root, paths = paths) else
    legacy_path(u$inputs$label_tables[[comp]], paths, must_exist = FALSE)
}
pkgs <- c("Seurat", "SeuratObject")
if (opt$check) quit(status = if (upstream_check(step, files, pkgs, root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages(library(Seurat))
options(future.globals.maxSize = 116000 * 1024^2, Seurat.object.assay.version = "v3")
out <- c(final = "integrated_final.rds", tumor = "tumor_object.rds", cancer = "cancer_cells.rds", analysis = "analysis_object.rds")
out <- vapply(out, function(f) upstream_out(step, f, root = root, paths = paths), "")

obj <- read_frozen_rds(files[["integrated"]])

# 1. labels of both compartments
labels <- rbind(readRDS(files[["tumor_labels"]]), readRDS(files[["liver_labels"]]))
if (anyDuplicated(rownames(labels))) stop("A cell is in both label tables")
if (!setequal(rownames(labels), colnames(obj))) {
  stop("The label tables and the integrated object hold different cells (", length(setdiff(colnames(obj), rownames(labels))),
       " cells without a label, ", length(setdiff(rownames(labels), colnames(obj))), " labels without a cell)")
}
obj <- AddMetaData(obj, metadata = labels[colnames(obj), c("celltype.l1", "celltype.l2", "Area_N_T", "Sub_Cluter")])
obj$celltype.l2 <- factor(obj$celltype.l2, levels = unlist(s$celltype_l2_levels))
obj$celltype.l1 <- factor(obj$celltype.l1, levels = unlist(s$celltype_l1_levels))
na_l2 <- table(as.character(labels[colnames(obj), "celltype.l2"])[is.na(obj$celltype.l2)])
if (length(na_l2)) stop("Labels outside the levels of celltype.l2: ", paste(names(na_l2), na_l2, sep = " = ", collapse = ", "))

# 2. clusters and niches
for (r in u$integrate$resolutions) {
  col <- paste0("SCT_snn_res.", r)
  obj@meta.data[[col]] <- factor_numeric(obj@meta.data[[col]])
}
obj$ClusterID <- factor_numeric(relabel(obj@meta.data[[paste0("SCT_snn_res.", s$cluster_resolution)]], s$cluster_merges))
obj$NicheID <- niche_ids(obj$AtoMx_niche_assignments, s$niche_map, s$niche_levels)

# 3. cells that passed AtoMx QC
obj <- subset_cells(obj, colnames(obj)[as.character(obj@meta.data[[s$qc_column]]) == "TRUE"])
saveRDS(obj, out[["final"]])

# 4. tumor object and cancer cells
tumor <- subset_cells(obj, tumor_object_cells(obj@meta.data, s$tumor_object))
tumor$True_cell_type <- true_celltype(tumor$celltype.l2, tumor$ClusterID, s$tumor_object$celltype_clusters)
saveRDS(tumor, out[["tumor"]])
rm(tumor); invisible(gc())
cc <- s$cancer_cell_object
saveRDS(subset_cells(obj, colnames(obj)[obj$celltype.l1 %in% cc$celltype_l1 & as.character(obj$ClusterID) %in% unlist(cc$clusters)]),
        out[["cancer"]])

# 5. analysis object
obj$celltype.l3 <- celltype_l3(obj$celltype.l2, unlist(s$cancer_subtypes), s$analysis_object$l3_join)
drop <- unlist(s$analysis_object$drop_columns)
miss <- setdiff(drop, names(obj@meta.data))
if (length(miss)) message("Columns to remove that the object does not have: ", paste(miss, collapse = ", "))
obj@meta.data <- obj@meta.data[, setdiff(names(obj@meta.data), drop), drop = FALSE]
saveRDS(obj, out[["analysis"]])
write_run_log(step, list(outputs = out, cells = ncol(obj)), root = root)
