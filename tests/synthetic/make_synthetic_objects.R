#!/usr/bin/env Rscript
# A small synthetic data set with the structure of the analysis objects, for
# trying the object-reading steps of the pipeline without the real data
# (stage 07 modes markers / embeddings / expression / signature, stage 14). It is random:
# nothing in it resembles a biological result.
#
# Written to <out>/Integrated/06_rds_outputs/:
#   Full_dataset_for_figure_plotting.rds   all cells; assays RNA and Updated_RNA
#       (counts and log-normalized data), reduction harmony_umap, one image per
#       slide (KOKOM1, WTKOM1) with cell centroids, cell outlines and
#       transcript positions, and the metadata columns the pipeline reads
#   Tumor_integrated_filtered_09_16_25.rds the cells of the tumor niches, minus
#       B cells and erythrocytes (as in the real tumor object), without images
#   Tumor_filtered_09_16_25.rds            the cancer cells, without images (stage 07 `signature`)
#   spatial_data_color_scheme.Rdata        palettes under the names the figures use
# The fields of view are real rows of config/fov_map.csv, so the FOV-to-sample
# join of the pipeline works; the fields named in config/fov_images.csv are
# always among them, so stage 14 can draw every panel of its manifest.
#
# Usage: Rscript tests/synthetic/make_synthetic_objects.R <out> [cells per FOV = 950] [FOVs per sample = 3]
# Then point `legacy_root` of config/paths.yml at <out>.

suppressPackageStartupMessages({ library(Matrix); library(data.table); library(Seurat); library(SeuratObject) })
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript tests/synthetic/make_synthetic_objects.R <out> [cells per FOV] [FOVs per sample]")
out <- args[1]; n_per_fov <- if (length(args) > 1) as.integer(args[2]) else 950L; n_fov <- if (length(args) > 2) as.integer(args[3]) else 3L
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "..", "..", "R", "config.R"))
root <- pipeline_root(script_dir)
params <- read_params(root)
set.seed(20261205)

fm <- fread(file.path(root, "config", "fov_map.csv"))
fovs <- fm[, .SD[sample(.N, min(.N, n_fov))], by = Sample_ID][, .(Sample_ID, slide_id, fov)]
img <- fread(file.path(root, "config", "fov_images.csv"), colClasses = "character")[fov != "top_niche", .(Sample_ID = sample, fov = as.integer(fov))]
fovs <- unique(rbind(fovs, fm[unique(img), on = c("Sample_ID", "fov"), nomatch = 0L][, .(Sample_ID, slide_id, fov)]))
l2 <- unlist(params$cellchat$celltype_order)
cancer <- unlist(params$figures$descriptive$cancer_subtypes)
l1_of <- function(x) ifelse(x %in% cancer, "Colon Cancer Cells", ifelse(grepl("Macrophages", x), "Macrophages",
                     ifelse(x %in% c("T Cells", "NK Cells"), "T NK Cells", x)))
niches <- unlist(params$figures$descriptive$niche_levels)
genes <- unique(c("Spp1", unlist(lapply(params$descriptive$expression$sets, function(s) unlist(s$genes))),
                  unlist(lapply(params$descriptive$signature$sets, function(s) unlist(s$genes))),
                  "Cxcl10", "Plac8", "Cd74", "Mki67", paste0("Gene", 1:160)))   # enough genes for the control-gene bins of AddModuleScore

md <- rbindlist(lapply(seq_len(nrow(fovs)), function(i) {
  # each FOV is a 0.5 mm square at its own place on the slide; one or two niches per FOV
  ox <- 1 + ((i - 1) %% 5) * 1.2; oy <- 1 + ((i - 1) %/% 5) * 1.2
  x <- runif(n_per_fov, 0, 0.5); nic <- sample(niches, 2)
  ct <- sample(l2, n_per_fov, TRUE, prob = rev(seq_along(l2))^1.5)
  data.table(SampleID = fovs$Sample_ID[i], fov = fovs$fov[i], slide = fovs$slide_id[i],
             x_slide_mm = ox + x, y_slide_mm = oy + runif(n_per_fov, 0, 0.5),
             NicheID = ifelse(x < 0.3, nic[1], nic[2]), celltype.l2 = ct)
}))
md[, `:=`(celltype.l1 = l1_of(celltype.l2), celltype.l3 = ifelse(celltype.l2 %in% cancer, "Colon Cancer Cells", celltype.l2),
          ClusterID = as.character(match(celltype.l2, l2)), slide_ID_numeric = unlist(params$descriptive$slide_numeric)[slide],
          Area_N_T = ifelse(NicheID %in% c("L1", "L2"), "Liver", "Tumor"), propNegative = runif(.N, 0, 0.02))]
md[, cell := sprintf("c_%d_%d_%d", slide_ID_numeric, fov, seq_len(.N)), by = .(slide, fov)]
n <- nrow(md)

# counts: a baseline, cell-type programs for a few genes, and Spp1 high in cancer cells
mu <- matrix(0.25, length(genes), n, dimnames = list(genes, md$cell))
for (k in seq_along(l2)) mu[sample(genes, 4), md$celltype.l2 == l2[k]] <- 2.5
mu["Spp1", md$celltype.l1 == "Colon Cancer Cells"] <- 4
counts <- Matrix(matrix(rpois(length(mu), mu), nrow(mu), dimnames = dimnames(mu)), sparse = TRUE)
counts["Spp1", 1] <- counts["Spp1", 1] + 1L                     # no all-zero cell
meta <- as.data.frame(md[, !c("cell", "slide")]); rownames(meta) <- md$cell
for (k in c("SampleID", "NicheID", "celltype.l1", "celltype.l2", "celltype.l3", "ClusterID"))
  meta[[k]] <- factor(meta[[k]], levels = switch(k, SampleID = unlist(params$study$conditions), NicheID = niches,
                                                  celltype.l2 = l2, ClusterID = as.character(seq_along(l2)), unique(meta[[k]])))
options(Seurat.object.assay.version = "v3")                     # the real objects hold v3 assays
obj <- CreateSeuratObject(counts = counts, assay = "RNA", meta.data = meta)
obj[["Updated_RNA"]] <- CreateAssayObject(counts = counts)
for (a in c("RNA", "Updated_RNA")) obj <- NormalizeData(obj, assay = a, verbose = FALSE)
DefaultAssay(obj) <- "Updated_RNA"
um <- cbind(match(md$celltype.l2, l2) %% 5 * 4 + rnorm(n), match(md$celltype.l2, l2) %/% 5 * 4 + rnorm(n))
dimnames(um) <- list(md$cell, c("harmonyumap_1", "harmonyumap_2"))
obj[["harmony_umap"]] <- CreateDimReducObject(um, key = "harmonyumap_", assay = "Updated_RNA")

# one image per slide: centroids, square outlines (12 um) and transcript positions of a few genes
for (sl in unique(md$slide)) {
  d <- md[slide == sl]; h <- 0.006
  seg <- d[, .(x = x_slide_mm + c(-h, h, h, -h, -h), y = y_slide_mm + c(-h, -h, h, h, -h)), by = cell][, .(x, y, cell)]
  mol_genes <- intersect(c("Spp1", "Cd44", "Cxcl10", "Plac8", "Ccl2", "Ccr2", "Gzmb", "Tnf", "Casp3", "Casp8"), genes)
  mols <- rbindlist(lapply(mol_genes, function(g) {
    k <- as.numeric(counts[g, d$cell]); j <- rep(seq_len(nrow(d)), k)
    data.table(x = d$x_slide_mm[j] + runif(length(j), -h, h), y = d$y_slide_mm[j] + runif(length(j), -h, h), gene = g)
  }))
  cents <- as.data.frame(d[, .(x = x_slide_mm, y = y_slide_mm, cell)])
  fov <- CreateFOV(coords = list(centroids = CreateCentroids(cents), segmentation = CreateSegmentation(as.data.frame(seg))),
                   type = c("segmentation", "centroids"), molecules = as.data.frame(mols), assay = "Updated_RNA")
  obj[[sl]] <- fov
}

dir <- file.path(out, "Integrated", "06_rds_outputs"); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(obj, file.path(dir, "Full_dataset_for_figure_plotting.rds"))
keep <- md[!NicheID %in% c("L1", "L2") & !celltype.l2 %in% c("B Cells", "Erythrocytes"), cell]
tumor <- subset(obj, cells = keep); for (im in Images(tumor)) tumor[[im]] <- NULL
saveRDS(tumor, file.path(dir, "Tumor_integrated_filtered_09_16_25.rds"))
cc_obj <- subset(obj, cells = md[celltype.l1 == "Colon Cancer Cells", cell]); for (im in Images(cc_obj)) cc_obj[[im]] <- NULL
saveRDS(cc_obj, file.path(dir, "Tumor_filtered_09_16_25.rds"))

hues <- function(k, s) grDevices::hcl(h = seq(15, 375, length.out = k + 1)[-1] + s, c = 80, l = 60)
color.l2 <- stats::setNames(hues(length(l2), 0), l2); l1 <- unique(md$celltype.l1); l3 <- unique(md$celltype.l3)
color.l1 <- stats::setNames(hues(length(l1), 10), l1); color.l3 <- stats::setNames(hues(length(l3), 20), l3)
color.clust <- stats::setNames(hues(length(l2), 30), as.character(seq_along(l2)))
color.sample <- stats::setNames(c("#0072B2", "#009E73", "#E69F00", "#D55E00"), unlist(params$study$conditions))
color.niche <- hues(length(niches), 40)                          # saved without names, as in the real file
save(color.l1, color.l2, color.l3, color.clust, color.sample, color.niche, file = file.path(dir, "spatial_data_color_scheme.Rdata"))
cat(sprintf("Synthetic objects written to %s: %d cells, %d genes, %d fields of view, images %s\n", dir, n, length(genes), nrow(fovs),
            paste(Images(obj), collapse = ", ")))
