#!/usr/bin/env Rscript
# Upstream step 01 - label-transfer reference (PROVENANCE: not re-run for the release).
#
# Merges the mouse liver atlas (Guilliams et al. 2022, steady state, downsampled
# to at most 3,000 cells per cell type) with the MC38 tumor scRNA-seq object
# (GSE164908; celltype.l2, renamed) and runs SCTransform and PCA, so that step 02
# can transfer its labels to the CosMx cells.
#
# Ported from Reference_datasets/GSE164908_RAW/Preparation_reference_liver_MC38_celltype_l2.R
# (the rebuild of 28 Jul 2025). The label transfer of step 02 used an earlier file,
# merged.MC38_celltype_l2.liver.rds of 20 May 2025, whose recipe is not saved and whose
# labels differ (it has CD4T, CD8T and H19+ CC, which this rebuild renames or lacks).
# Step 02 therefore reads the 20 May file (config/upstream.yml inputs$reference);
# this script documents how such a reference is built and is not part of the chain.
#
# Changes from the original: the atlas is downsampled over all of its cell types
# (the original loop stopped at the 17th) with a fixed seed (the original had
# none); the UMAP of the reference and the profile matrix (not used by step 02)
# are left out.
#
# Usage:
#   Rscript scripts/01_reference.R --check     inputs and packages only
#   Rscript scripts/01_reference.R             build results/upstream/01_reference/reference_celltype_l2_liver.rds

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
step <- "01_reference"
src <- u$inputs$reference_sources
files <- c(liver_atlas_counts = legacy_path(src$liver_atlas_counts, paths, must_exist = FALSE),
           liver_atlas_annotation = legacy_path(src$liver_atlas_annotation, paths, must_exist = FALSE),
           mc38_object = legacy_path(src$mc38_object, paths, must_exist = FALSE))
pkgs <- c("Seurat", "SeuratObject")
if (opt$check) quit(status = if (upstream_check(step, files, pkgs, root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages(library(Seurat))
options(future.globals.maxSize = 116000 * 1024^2)
s <- u$reference
out_file <- upstream_out(step, "reference_celltype_l2_liver.rds", root = root, paths = paths)

# liver atlas: counts, annotation, at most `max_cells_per_atlas_type` cells per type
annot <- utils::read.csv(files[["liver_atlas_annotation"]])
mat <- Seurat::Read10X(files[["liver_atlas_counts"]])
stopifnot(all(annot$cell %in% colnames(mat)))
atlas <- CreateSeuratObject(counts = as.sparse(mat[, annot$cell]))
rownames(annot) <- annot$cell
atlas$sample <- annot[colnames(atlas), "sample"]
atlas$celltype <- annot[colnames(atlas), "annot"]
set.seed(20250728)
keep <- unlist(lapply(split(annot$cell, annot$annot), function(cells)
  if (length(cells) > s$max_cells_per_atlas_type) sample(cells, s$max_cells_per_atlas_type) else cells), use.names = FALSE)
atlas <- subset(atlas, cells = keep)
atlas <- subset(atlas, cells = colnames(atlas)[atlas$celltype %in% unlist(s$atlas_types)])
atlas$orig.ident <- "liver_atlas"
atlas@meta.data <- atlas@meta.data[, c("orig.ident", "nCount_RNA", "nFeature_RNA", "sample", "celltype")]

# MC38 tumor cells and immune cells, celltype.l2 renamed
mc38 <- read_frozen_rds(files[["mc38_object"]])
DefaultAssay(mc38) <- "RNA"
mc38 <- DietSeurat(mc38, assays = "RNA")
mc38@meta.data <- data.frame(orig.ident = mc38$orig.ident, nCount_RNA = mc38$nCount_RNA, nFeature_RNA = mc38$nFeature_RNA,
                             sample = mc38$SampleID, celltype = as.character(mc38$celltype.l2), row.names = colnames(mc38))
mc38 <- subset(mc38, cells = colnames(mc38)[!mc38$celltype %in% unlist(s$mc38_drop)])
mc38$celltype <- relabel(mc38$celltype, s$mc38_rename)

ref <- merge(x = atlas, y = mc38)
ref <- SCTransform(ref, verbose = FALSE)
ref <- RunPCA(ref, verbose = FALSE)
message("Cells per reference type:"); print(table(ref$celltype))
saveRDS(ref, out_file)
write_run_log(step, list(output = out_file, cells = ncol(ref)), root = root)
