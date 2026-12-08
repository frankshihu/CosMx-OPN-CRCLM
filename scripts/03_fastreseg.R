#!/usr/bin/env Rscript
# Upstream step 03 - FastReseg resegmentation of one slide (PROVENANCE: not re-run
# for the release).
#
#   1. writes the transcripts of the slide (AtoMx flat file; transcripts outside
#      cells removed) as one file per FOV;
#   2. flags cells whose transcripts show spatial dependency of their cell-type
#      score (fastReseg_flag_all_errors; cell types = predicted.celltype.l1 of step 02);
#   3. resegments with fastReseg_full_pipeline. The two slides were run differently:
#        KOKOM1  the standard call failed for this slide; as suggested by the vendor,
#                the score baseline and distance cutoffs come from runPreprocess(),
#                and the transcripts of SVM class 0 are removed from the flagged
#                files before the full pipeline is run on them;
#        WTKOM1  the standard call on the per-FOV files, and the count matrix is
#                rebuilt from the exported <n>_updated_transDF.csv files;
#   4. keeps the cells present both before and after resegmentation (cells that
#      were split or newly formed are dropped), adds the resegmented counts as
#      assay Updated_RNA and FastReseg's per-cell table (updated_celltype, ...)
#      to the metadata;
#   5. SCTransform of Updated_RNA, PCA, Harmony over tissue.id, clusters, UMAP.
# Output: results/upstream/03_fastreseg/<slide>_fastreseg.rds, the counterpart of
# Liver_<slide>/FastReseg/seuratObject_FastReseg.Rds. FastReseg's own files go to
# results/upstream/03_fastreseg/<slide>/.
#
# Ported from Rscripts/Liver_KOKOM1_FastReseg_Seurat.R and
# Rscripts/Liver_WTKOM1_FastReseg_Seurat.R. Left out: the single-FOV test run,
# plots and comparisons. Changed: the KOKOM1 filtered files are paired with the
# rows of the file table by row number, the name FastReseg gives them (the
# original paired them by FOV id; the two are the same when FOV ids run 1..n,
# which the run records in fastreseg_files.csv).
#
# Usage:
#   Rscript scripts/03_fastreseg.R KOKOM1 --check
#   Rscript scripts/03_fastreseg.R KOKOM1                 input: step 02 output
#   Rscript scripts/03_fastreseg.R KOKOM1 --from-legacy   input: the existing step-02 object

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
s <- u$fastreseg
slide <- opt$positional[1]
if (is.na(slide) || !slide %in% names(s$slides)) stop("Usage: 03_fastreseg.R <", paste(names(s$slides), collapse = "|"), "> [--check] [--from-legacy]")
ss <- s$slides[[slide]]
step <- "03_fastreseg"
input <- if (opt$from_legacy) legacy_path(u$legacy_objects$import[[slide]], paths, must_exist = FALSE) else
  results_path("upstream", "02_import", paste0(slide, "_import.rds"), root = root, paths = paths)
files <- c(import_object = input, transcripts = legacy_path(u$inputs$slides[[slide]]$transcripts, paths, must_exist = FALSE))
pkgs <- c("Seurat", "SeuratObject", "harmony", "FastReseg", "data.table", "Matrix", "fs")
if (opt$check) quit(status = if (upstream_check(paste0(step, "_", slide), files, pkgs, root = root, paths = paths)) 0 else 1)
need_packages(pkgs)
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
options(future.globals.maxSize = 96000 * 1024^2)
out_file <- upstream_out(step, paste0(slide, "_fastreseg.rds"), root = root, paths = paths)
work <- dirname(results_path("upstream", step, slide, "x", root = root, paths = paths))
wd <- setwd(work); on.exit(setwd(wd), add = TRUE)       # FastReseg writes relative to the working folder

obj <- read_frozen_rds(files[["import_object"]])
counts <- Matrix::t(assay_counts(obj, "RNA"))       # cells x genes
cell_types <- stats::setNames(as.character(obj$predicted.celltype.l1), colnames(obj))

# 1. transcripts per FOV
tx <- fread_gz(files[["transcripts"]])
tx[, transcript_id := seq_len(.N)]
tx <- tx[cell_ID != 0, .(transcript_id, cell, x_global_px, y_global_px, z, target, fov)]
info <- write_per_fov_transcripts(tx, "perFOV_txFile")
rm(tx); invisible(gc())

common <- list(counts = as.matrix(counts), clust = cell_types, refProfiles = NULL, transcript_df = NULL,
               filepath_coln = "file_path", prefix_colns = NULL, pixel_size = s$pixel_size, zstep_size = s$zstep_size,
               transID_coln = "transcript_id", transGene_coln = "target", cellID_coln = "cell",
               spatLocs_colns = c("x_global_px", "y_global_px", "z"), extracellular_cellID = NULL,
               percentCores = s$percent_cores, flagModel_TransNum_cutoff = s$flag_model_trans_num_cutoff)

# 2. flag cells
flag <- do.call(FastReseg::fastReseg_flag_all_errors, c(common, list(
  transDF_fileInfo = info, fovOffset_colns = unlist(ss$flag_fov_offset),
  flagCell_lrtest_cutoff = s$flag_cell_lrtest_cutoff, svmClass_score_cutoff = s$svm_class_score_cutoff,
  path_to_output = "res1f_flagErrors", return_trimmed_perCell = TRUE, ctrl_genes = NULL)))
st <- flag$combined_modStats_ToFlagCells
message(sum(st$lrtest_nlog10P > s$flag_cell_lrtest_cutoff, na.rm = TRUE), " of ", nrow(st), " evaluated cells flagged")

# 3. resegmentation
cutoffs <- list(cellular_distance_cutoff = NULL, score_baseline = NULL)
full_info <- info
if (isTRUE(ss$filter_svm_class_0)) {
  prep <- FastReseg::runPreprocess(
    counts = as.matrix(counts), clust = cell_types, refProfiles = NULL, score_baseline = NULL,
    lowerCutoff_transNum = NULL, higherCutoff_transNum = NULL, imputeFlag_missingCTs = FALSE, ctrl_genes = NULL,
    svmClass_score_cutoff = s$svm_class_score_cutoff, molecular_distance_cutoff = s$molecular_distance_cutoff,
    cellular_distance_cutoff = ss$preprocess_cellular_distance_cutoff, transcript_df = NULL, transDF_fileInfo = info,
    filepath_coln = "file_path", prefix_colns = c("slide", "fov"), fovOffset_colns = c("stage_X", "stage_Y"),
    pixel_size = s$pixel_size, zstep_size = s$zstep_size, transID_coln = NULL, transGene_coln = "target",
    cellID_coln = "CellId", spatLocs_colns = c("x", "y", "z"), extracellular_cellID = 0)
  cutoffs <- list(cellular_distance_cutoff = prep$cutoffs_list$cellular_distance_cutoff,
                  score_baseline = prep$cutoffs_list$score_baseline)
  full_info <- filter_svm_class0(info, "res1f_flagErrors", "filtered_TxFiles")
}
utils::write.csv(data.frame(full_info, fov_equals_row = isTRUE(attr(full_info, "fov_equals_row"))), "fastreseg_files.csv", row.names = FALSE)
res <- do.call(FastReseg::fastReseg_full_pipeline, c(common, list(
  transDF_fileInfo = full_info, fovOffset_colns = unlist(ss$full_fov_offset),
  molecular_distance_cutoff = s$molecular_distance_cutoff,
  cellular_distance_cutoff = cutoffs$cellular_distance_cutoff, score_baseline = cutoffs$score_baseline,
  lowerCutoff_transNum = NULL, higherCutoff_transNum = NULL, imputeFlag_missingCTs = TRUE,
  flagCell_lrtest_cutoff = s$flag_cell_lrtest_cutoff, svmClass_score_cutoff = s$svm_class_score_cutoff,
  svm_args = s$svm_args, groupTranscripts_method = s$group_transcripts_method,
  spatialMergeCheck_method = s$spatial_merge_check_method, cutoff_spatialMerge = s$cutoff_spatial_merge,
  path_to_output = "res_fullPipeline", save_intermediates = TRUE, return_perCellData = TRUE, combine_extra = FALSE)))
saveRDS(res, "refineAll_res.rds")

# 4. cells present before and after; resegmented counts as Updated_RNA
expr <- if (isTRUE(ss$count_matrix_from_transcripts)) gene_by_cell_from_transcripts("res_fullPipeline") else res$updated_perCellExprs
dt <- as.data.frame(res$updated_perCellDT)
keep <- Reduce(intersect, list(dt$updated_cellID, colnames(expr), colnames(obj)))
keep <- colnames(obj)[colnames(obj) %in% keep]
message(length(keep), " of ", ncol(obj), " cells kept (", ncol(obj) - length(keep), " split or changed by FastReseg are dropped)")
obj <- subset_cells(obj, keep)
missing_genes <- setdiff(rownames(obj), rownames(expr))
if (length(missing_genes)) stop(length(missing_genes), " gene(s) of the object have no resegmented counts, e.g. ", missing_genes[1])
obj[["Updated_RNA"]] <- CreateAssayObject(counts = expr[rownames(obj), keep])
rownames(dt) <- dt$updated_cellID
names(dt)[names(dt) %in% c("x", "y", "z")] <- paste0("FastReseg_", names(dt)[names(dt) %in% c("x", "y", "z")])
obj <- AddMetaData(obj, metadata = dt[keep, , drop = FALSE])

# 5. SCTransform of the resegmented counts
obj <- seurat_standard(obj, "Updated_RNA", s)
setwd(wd)
saveRDS(obj, out_file)
write_run_log(paste0(step, "_", slide), list(output = out_file, cells = ncol(obj)), root = root)
