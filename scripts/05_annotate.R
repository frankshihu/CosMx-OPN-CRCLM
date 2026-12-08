#!/usr/bin/env Rscript
# Upstream step 05 - cell-type annotation of the tumor or the liver compartment
# (PROVENANCE: not re-run for the release).
#
#   1. SCTransform of the RNA assay (original segmentation), PCA, Harmony over
#      tissue.id, clusters; the clusters at resolution 0.8, with the merges of the
#      original script, are Tumor_Cluster / Normal_Cluster;
#   2. each cluster is subclustered (resolution 0.6) and its cells keep the cell
#      type FastReseg gave them (updated_celltype), except in the subclusters the
#      authors relabelled after reviewing markers (config/upstream.yml
#      annotate$<compartment>$overrides);
#   3. celltype.l2 (labels tidied), celltype.l1 (broader groups), Area_N_T (the
#      clusters at the tumor-liver interface) and the cluster name, one row per
#      cell: the label table that step 06 joins to the integrated object.
# Outputs in results/upstream/05_annotate/: <compartment>_labels.rds (counterpart of
# Integrated/06_rds_outputs/colon_cancer_celltype.l2_revised.rds or
# normal_liver_celltype.l2_revised.rds) and <compartment>_subclusters.csv (cluster,
# subcluster and label of every cell, the content of the per-cluster
# *_meta_data.csv files in Integrated/03_cluster_annotation/).
#
# The overrides were decided by eye on subclusters; a new run of the
# subclustering numbers the subclusters anew, so the overrides apply to the
# original subclusters only. The label tables are therefore deposited with the
# analysis objects, and step 06 uses them by default. Run this step to see how
# they were made, or with your own overrides.
#
# Ported from Rscripts/Liver_ingegrated_Cancer_07_07_25.R and
# Rscripts/Liver_ingegrated_Normal_07_07_25.R. Corrected: the typo
# `Colon_CancerizeData` (NormalizeData) of the tumor script. RECONSTRUCTED (liver):
# two renames that are not in the liver script but are in the saved label table,
# made by hand before it was saved: "Kuffer Cells" (sic, two subclusters) ->
# "Kupffer Cells" and "CD8T" -> "T Cells" (`label_fixes`, `l2_final_rename`).
# Left out: the annotation at resolution 1.4 from a key file (overwritten later in
# the scripts), marker tables, plots and the exploratory analyses of the scripts.
#
# Usage:
#   Rscript scripts/05_annotate.R tumor --check
#   Rscript scripts/05_annotate.R tumor                  input: step 04 output
#   Rscript scripts/05_annotate.R liver --from-legacy    input: the existing compartment object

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
comp <- opt$positional[1]
if (is.na(comp) || !comp %in% c("tumor", "liver")) stop("Usage: 05_annotate.R <tumor|liver> [--check] [--from-legacy]")
common <- u$annotate$common
s <- utils::modifyList(common, u$annotate[[comp]])
step <- "05_annotate"
input <- if (opt$from_legacy) legacy_path(u$legacy_objects[[paste0(comp, "_compartment")]], paths, must_exist = FALSE) else
  results_path("upstream", "04_integrate", paste0(comp, "_compartment.rds"), root = root, paths = paths)
files <- c(compartment = input)
pkgs <- c("Seurat", "SeuratObject", "harmony")
if (opt$check) quit(status = if (upstream_check(paste0(step, "_", comp), files, pkgs, root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages(library(Seurat))
options(future.globals.maxSize = 116000 * 1024^2, Seurat.object.assay.version = "v3")
out_labels <- upstream_out(step, paste0(comp, "_labels.rds"), root = root, paths = paths)
out_sub <- upstream_out(step, paste0(comp, "_subclusters.csv"), root = root, paths = paths)

obj <- read_frozen_rds(files[["compartment"]])

# 1. clusters of the compartment
obj <- seurat_standard(obj, s$assay, s)
cl <- merge_clusters(obj@meta.data[[paste0("SCT_snn_res.", s$cluster_resolution)]], s$cluster_merges)
obj@meta.data[[s$cluster_column]] <- factor_numeric(cl)

# 2. subclusters of each cluster; labels with the overrides
sub_col <- paste0("SCT_snn_res.", s$subcluster_resolution)
sub <- do.call(rbind, lapply(levels(obj@meta.data[[s$cluster_column]]), function(k) {
  cells <- colnames(obj)[obj@meta.data[[s$cluster_column]] == k]
  x <- seurat_cluster(subset_cells(obj, cells), s, umap = FALSE, resolutions = s$subcluster_resolutions)
  data.frame(cell = colnames(x), cluster = k, subcluster = as.character(x@meta.data[[sub_col]]),
             updated_celltype = as.character(x$updated_celltype), stringsAsFactors = FALSE)
}))
sub$label <- apply_subcluster_overrides(sub$updated_celltype, sub$cluster, sub$subcluster, s$overrides)
utils::write.csv(sub, out_sub, row.names = FALSE)

# 3. label table
rownames(sub) <- sub$cell
sub <- sub[colnames(obj), ]
tab <- label_table(obj@meta.data, sub$cluster, sub$label, s, common)
message("celltype.l2:"); print(table(tab$celltype.l2, useNA = "ifany"))
saveRDS(tab, out_labels)
write_run_log(paste0(step, "_", comp), list(outputs = c(out_labels, out_sub), cells = nrow(tab)), root = root)
