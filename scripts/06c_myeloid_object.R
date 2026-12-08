#!/usr/bin/env Rscript
# Upstream step 06c - the myeloid object of Fig. 5 (PROVENANCE: not re-run for
# the release; the subset is RECONSTRUCTED).
#
#   1. monocytes, M1-like and M2-like macrophages of the analysis object
#      -> myeloid_subset.rds (Integrated/06_rds_outputs/Myeloid_subset.rds);
#   2. SCTransform of Updated_RNA, PCA, Harmony over SampleID, clusters
#      (resolutions 0.4-1.0), UMAP; the clusters at resolution 0.4 judged to be
#      bona fide myeloid cells are kept and processed again (resolutions 0.1-0.3,
#      UMAP with repulsion 2);
#   3. Slingshot (scop::RunSlingshot) on celltype.l2 over harmony_umap, starting at
#      the monocytes: the fit of the submitted Fig. 5 (when scop is installed)
#      -> myeloid_object.rds (Myeloid_cleaned.rds, the input of scripts/13).
#
# Ported from Rscripts/Myeloid_subset_analysis.R. RECONSTRUCTED: no saved script
# writes Myeloid_subset.rds (18 Feb 2026); the subset rule (the three myeloid cell
# types of celltype.l2) is checked by tools/verify_upstream_lineage.R, which also
# tells whether the cells come from the analysis object or the tumor object.
# Harmony integrates over SampleID, the condition label (docs/ANALYSIS_NOTES.md,
# note 6). Left out: marker tables, plots and the Monocle3 trial of the script.
#
# Usage:
#   Rscript scripts/06c_myeloid_object.R --check
#   Rscript scripts/06c_myeloid_object.R                  input: step 06 output
#   Rscript scripts/06c_myeloid_object.R --from-legacy    input: the existing analysis object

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
s <- u$myeloid
step <- "06c_myeloid"
files <- c(analysis_object = if (opt$from_legacy) legacy_path(u$legacy_objects$analysis_object, paths, must_exist = FALSE) else
             results_path("upstream", "06_finalize", "analysis_object.rds", root = root, paths = paths))
pkgs <- c("Seurat", "SeuratObject", "harmony")
if (opt$check) quit(status = if (upstream_check(step, files, c(pkgs, "scop"), root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages(library(Seurat))
options(future.globals.maxSize = 116000 * 1024^2, Seurat.object.assay.version = "v3")
out <- c(subset = "myeloid_subset.rds", object = "myeloid_object.rds")
out <- vapply(out, function(f) upstream_out(step, f, root = root, paths = paths), "")

# 1. myeloid cells
obj <- read_frozen_rds(files[["analysis_object"]])
obj <- subset_cells(obj, colnames(obj)[as.character(obj$celltype.l2) %in% unlist(s$celltypes)])
message(ncol(obj), " myeloid cells")
saveRDS(obj, out[["subset"]])

# 2. clusters; bona fide myeloid clusters processed again
obj <- seurat_standard(obj, s$assay, s)
obj <- subset_cells(obj, colnames(obj)[as.character(obj@meta.data[[s$keep_clusters_column]]) %in% unlist(s$keep_clusters)])
for (col in c(s$keep_clusters_column, "celltype.l2", "ClusterID")) if (is.factor(obj@meta.data[[col]])) obj@meta.data[[col]] <- droplevels(obj@meta.data[[col]])
s2 <- utils::modifyList(s, list(resolutions = s$clean_resolutions, umap = s$clean_umap))
obj <- seurat_standard(obj, s$assay, s2)

# 3. Slingshot of the submitted Fig. 5
if (requireNamespace("scop", quietly = TRUE)) {
  sl <- s$slingshot
  obj <- scop::RunSlingshot(obj, group.by = sl$group_by, reduction = sl$reduction, start = sl$start)
} else {
  message("scop is not installed: the submitted Slingshot fit is not added (scripts/13 refits it).")
}
saveRDS(obj, out[["object"]])
write_run_log(step, list(outputs = out, cells = ncol(obj)), root = root)
