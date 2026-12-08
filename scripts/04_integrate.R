#!/usr/bin/env Rscript
# Upstream step 04 - both slides merged and integrated (PROVENANCE: not re-run
# for the release; partly RECONSTRUCTED).
#
#   1. merges the two FastReseg objects (cell names prefixed slide1_ for KOKOM1 and
#      slide2_ for WTKOM1), keeps the cells with at least 50 resegmented counts,
#      removes metadata columns by position as the original script did, and sets
#      SampleID (the four conditions) and the AtoMx niche levels;
#   2. SCTransform of Updated_RNA, PCA, Harmony over tissue.id, clusters at
#      resolutions 0.4-1.0, UMAP;
#   3. splits the cells into the normal-liver compartment (AtoMx niches 5 and 8)
#      and the tumor compartment (all other niches) for step 05.
# Outputs in results/upstream/04_integrate/: integrated.rds (counterpart of
# Integrated/06_rds_outputs/post_fastreseg_revised.rds), tumor_compartment.rds
# (colon_cancer_revised.rds) and liver_compartment.rds (normal_liver_revised.rds).
#
# Ported from Rscripts/Liver_ingegrated_Seurat_FastReseg_07_01_25.R.
# RECONSTRUCTED: no saved script writes post_fastreseg_revised.rds or the two
# compartment objects (4-7 Sep 2025); they were made interactively. Evidence used:
#   - the script keeps Updated_RNA only (DietSeurat), but steps 05 and 06 and the
#     analysis objects use the RNA assay too, so both assays are kept here;
#   - the script prefixes the cells wtko_ / koko_ (WTKOM1 first); the objects have
#     slide1_ (KOKOM1) and slide2_ (WTKOM1), KOKOM1 first;
#   - no script filters cells here, but 55,121 cells of the FastReseg objects are
#     missing from the integrated object, all with 5-49 resegmented counts, while
#     every cell kept has 50 or more: the filter nCount_Updated_RNA >= 50;
#   - step 06 reads clusters at resolutions 0.4, 0.6, 0.8 and 1 of this object
#     (the script's settings), and the compartments are split by AtoMx niche as
#     in the script (it split the merged object before SCTransform; the split
#     is the same, by cell).
# tools/verify_upstream_lineage.R checks these claims against the existing objects.
# Left out: the cluster renames of the script at resolution 0.8 and its
# annotation at resolution 1.4 (superseded by steps 05-06), marker tables, plots
# and the exploratory analyses that follow in the script.
#
# Usage:
#   Rscript scripts/04_integrate.R --check
#   Rscript scripts/04_integrate.R                  inputs: step 03 outputs
#   Rscript scripts/04_integrate.R --from-legacy    inputs: the existing FastReseg objects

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
s <- u$integrate
step <- "04_integrate"
slides <- names(s$cell_prefixes)                       # merge order: KOKOM1 first, as in the existing objects
files <- vapply(slides, function(sl) if (opt$from_legacy) legacy_path(u$legacy_objects$fastreseg[[sl]], paths, must_exist = FALSE) else
  results_path("upstream", "03_fastreseg", paste0(sl, "_fastreseg.rds"), root = root, paths = paths), "")
names(files) <- paste0("fastreseg_", slides)
pkgs <- c("Seurat", "SeuratObject", "harmony")
if (opt$check) quit(status = if (upstream_check(step, files, pkgs, root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages(library(Seurat))
options(future.globals.maxSize = 116000 * 1024^2, Seurat.object.assay.version = "v3")
out <- c(integrated = "integrated.rds", tumor = "tumor_compartment.rds", liver = "liver_compartment.rds")
out <- vapply(out, function(f) upstream_out(step, f, root = root, paths = paths), "")

# 1. merge
objs <- lapply(files, function(f) {
  o <- read_frozen_rds(f)
  DefaultAssay(o) <- "Updated_RNA"
  DietSeurat(o, assays = unlist(s$keep_assays))
})
md_names <- lapply(objs, function(o) names(o@meta.data))
if (!identical(md_names[[1]], md_names[[2]])) stop("The metadata columns of the two slides differ; the positional removal would hit different columns.")
merged <- merge(objs[[1]], y = objs[[2]], add.cell.ids = unname(unlist(s$cell_prefixes)), project = "Integrated")
rm(objs); invisible(gc())
low <- merged$nCount_Updated_RNA < s$min_count_updated_rna
message(sum(low), " cells with fewer than ", s$min_count_updated_rna, " resegmented counts removed")
merged <- subset_cells(merged, colnames(merged)[!low])
md <- drop_columns_by_position(merged@meta.data, s$drop_metadata_positions)
utils::write.csv(data.frame(column = attr(md, "dropped"), action = "removed"),
                 results_path("upstream", step, "metadata_columns.csv", root = root, paths = paths), row.names = FALSE)
attr(md, "dropped") <- NULL
merged@meta.data <- md
merged$SampleID <- factor(merged$tissue.id, levels = unlist(s$sample_levels))
merged$AtoMx_niche_assignments <- factor(merged$AtoMx_niche_assignments, levels = unlist(u$import$niche_levels))
if (anyNA(merged$SampleID)) stop("tissue.id values outside sample_levels")

# 2. SCTransform of the resegmented counts, Harmony over the tissue pieces
merged <- seurat_standard(merged, s$assay, s)
saveRDS(merged, out[["integrated"]])

# 3. compartments
comp <- compartment_of(merged$AtoMx_niche_assignments, s$liver_niches)
message("Cells per compartment:"); print(table(comp))
saveRDS(subset_cells(merged, colnames(merged)[comp == "tumor"]), out[["tumor"]])
saveRDS(subset_cells(merged, colnames(merged)[comp == "liver"]), out[["liver"]])
write_run_log(step, list(outputs = out, cells = ncol(merged)), root = root)
