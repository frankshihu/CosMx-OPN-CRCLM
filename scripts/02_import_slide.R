#!/usr/bin/env Rscript
# Upstream step 02 - import of one slide (PROVENANCE: not re-run for the release).
#
# For the AtoMx Seurat export of one slide (original segmentation):
#   1. removes the AtoMx normalisations, reductions and graphs of other projects and
#      shortens the names of the rest; removes and renames AtoMx metadata columns
#      (by position, as the original scripts did; the names removed are recorded);
#   2. assigns each cell to its tissue piece from its FOV (tissue.id) and writes the
#      FOVs that failed AtoMx QC in more than 5% of cells (a table only; no cell is removed here);
#   3. SCTransform of the RNA assay, PCA, Harmony over tissue.id, clusters and UMAP;
#   4. transfers the cell-type labels of the reference (step 01) to every cell:
#      predicted.celltype.l1 and its score. FastReseg (step 03) uses these labels.
# Output: results/upstream/02_import/<slide>_import.rds, the counterpart of
# Liver_<slide>/Seurat/06_rds_outputs/nano_obj_<slide>_harmony_integrated.Rds.
#
# Ported from Rscripts/Liver_KOKOM1_proscessing_Seurat.R and
# Rscripts/Liver_WTKOM1_proscessing_Seurat.R (the same steps for both slides; only
# the FOV ranges of the tissue pieces differ). Marker tables, plots and the
# reference UMAP of the originals are left out: they do not change the object.
#
# Usage:
#   Rscript scripts/02_import_slide.R KOKOM1 --check
#   Rscript scripts/02_import_slide.R KOKOM1
#   Rscript scripts/02_import_slide.R WTKOM1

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
s <- u$import
slide <- opt$positional[1]
if (is.na(slide) || !slide %in% names(s$slides)) stop("Usage: 02_import_slide.R <", paste(names(s$slides), collapse = "|"), "> [--check]")
step <- "02_import"
files <- c(atomx_object = legacy_path(u$inputs$slides[[slide]]$atomx_object, paths, must_exist = FALSE),
           reference = legacy_path(u$inputs$reference, paths, must_exist = FALSE))
pkgs <- c("Seurat", "SeuratObject", "harmony")
if (opt$check) quit(status = if (upstream_check(paste0(step, "_", slide), files, pkgs, root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages(library(Seurat))
options(future.globals.maxSize = 116000 * 1024^2, Seurat.object.assay.version = "v3")
out_file <- upstream_out(step, paste0(slide, "_import.rds"), root = root, paths = paths)

obj <- read_frozen_rds(files[["atomx_object"]])

# 1. AtoMx parts of other projects; shorter names
for (a in intersect(unlist(s$drop_assays), names(obj@assays))) obj@assays[[a]] <- NULL
for (r in intersect(unlist(s$drop_reductions), names(obj@reductions))) obj@reductions[[r]] <- NULL
for (g in intersect(unlist(s$drop_graphs), names(obj@graphs))) obj@graphs[[g]] <- NULL
names(obj@reductions)[seq_along(s$rename_reductions)] <- unlist(s$rename_reductions)
names(obj@graphs)[seq_along(s$rename_graphs)] <- unlist(s$rename_graphs)
md <- drop_columns_by_position(obj@meta.data, s$drop_metadata_positions)
dropped <- attr(md, "dropped")
md <- rename_columns_by_position(md, s$rename_metadata$positions, s$rename_metadata$names)
renamed <- attr(md, "renamed")
attr(md, "dropped") <- NULL; attr(md, "renamed") <- NULL
obj@meta.data <- md
utils::write.csv(data.frame(column = c(dropped, names(renamed)), action = c(rep("removed", length(dropped)), paste("renamed to", renamed))),
                 results_path("upstream", step, paste0(slide, "_metadata_columns.csv"), root = root, paths = paths), row.names = FALSE)
obj$AtoMx_RNA_res.1_clusters <- factor_numeric(obj$AtoMx_RNA_res.1_clusters)
obj$AtoMx_niche_assignments <- factor(obj$AtoMx_niche_assignments, levels = unlist(s$niche_levels))

# 2. tissue pieces; FOVs that failed AtoMx QC
obj$tissue.id <- tissue_from_fov(obj$fov, s$slides[[slide]]$tissue_fovs)
qc <- as.data.frame(prop.table(table(fov = obj$fov, flag = obj$qcFlagsFOV), margin = 2))
utils::write.csv(qc[qc$flag == "Fail" & qc$Freq > 0.05, ],
                 results_path("upstream", step, paste0(slide, "_failed_fov.csv"), root = root, paths = paths), row.names = FALSE)

# 3. SCTransform of the original counts, Harmony over the tissue pieces
obj <- seurat_standard(obj, "RNA", s)

# 4. label transfer from the reference
lt <- s$label_transfer
ref <- read_frozen_rds(files[["reference"]])
DefaultAssay(ref) <- "RNA"
ref <- subset(ref, cells = colnames(ref)[!ref$celltype %in% unlist(lt$exclude_reference_types)])
ref <- SCTransform(ref, verbose = FALSE)
ref <- RunPCA(ref, verbose = FALSE)
DefaultAssay(obj) <- "SCT"
dims <- seq_len(lt$dims)
anchors <- FindTransferAnchors(reference = ref, query = obj, normalization.method = "SCT", reference.reduction = "pca", dims = dims)
pred <- TransferData(anchorset = anchors, refdata = ref[[lt$reference_label, drop = TRUE]], dims = dims)
obj$predicted.celltype.l1 <- pred[colnames(obj), "predicted.id"]
obj$predicted.celltype.l1.score <- pred[colnames(obj), "prediction.score.max"]
rm(ref, anchors); invisible(gc())
message("Predicted cell types:"); print(table(obj$predicted.celltype.l1))

saveRDS(obj, out_file)
write_run_log(paste0(step, "_", slide), list(output = out_file, cells = ncol(obj)), root = root)
