# Unit tests: helpers of the upstream steps (R/upstream.R) and the settings in
# config/upstream.yml. The Seurat, harmony and FastReseg steps are not run here.
root <- Sys.getenv("COSMX_PIPELINE_ROOT")
for (f in c("config.R", "upstream.R")) source(file.path(root, "R", f))
u <- upstream_settings(root)

test_that("factor_numeric orders cluster ids as numbers", {
  x <- factor_numeric(c("10", "2", "0", "2"))
  expect_equal(levels(x), c("0", "2", "10"))
  expect_equal(as.character(x), c("10", "2", "0", "2"))
})

test_that("tissue_from_fov follows the FOV ranges and rejects other FOVs", {
  r <- u$import$slides$KOKOM1$tissue_fovs
  expect_equal(tissue_from_fov(c(1, 123, 124, 213), r), c("KOt-WTm", "KOt-WTm", "KOt-KOm", "KOt-KOm"))
  expect_error(tissue_from_fov(214, r), "outside every range")
  expect_error(tissue_from_fov(1, list(a = c(1, 5), b = c(5, 9))), "overlap")
  w <- u$import$slides$WTKOM1$tissue_fovs
  expect_equal(tissue_from_fov(c(156, 157, 331), w), c("WTt-WTm", "WTt-KOm", "WTt-KOm"))
})

test_that("metadata columns are removed and renamed by position, and reported", {
  df <- as.data.frame(setNames(as.list(1:6), letters[1:6]))
  d <- drop_columns_by_position(df, c(2, 4))
  expect_equal(names(d), c("a", "c", "e", "f"))
  expect_equal(attr(d, "dropped"), c("b", "d"))
  expect_error(drop_columns_by_position(df, 7), "outside 1..6")
  r <- rename_columns_by_position(d, c(1, 4), c("A", "F"))
  expect_equal(names(r), c("A", "c", "e", "F"))
  expect_equal(attr(r, "renamed"), c(a = "A", f = "F"))
})

test_that("settings read from the existing objects are in place", {
  expect_equal(names(u$integrate$cell_prefixes), c("KOKOM1", "WTKOM1"))
  expect_equal(unname(unlist(u$integrate$cell_prefixes)), c("slide1", "slide2"))
  expect_equal(u$integrate$min_count_updated_rna, 50)
  drop <- unlist(u$finalize$analysis_object$drop_columns)
  expect_length(drop, 41L)
  # the analysis steps read these columns, so they must stay in the analysis object
  expect_false(any(c("celltype.l1", "celltype.l2", "celltype.l3", "NicheID", "ClusterID", "SampleID", "Area_N_T", "fov") %in% drop))
})

test_that("the positions of config/upstream.yml are those of the original scripts", {
  expect_equal(unlist(u$import$drop_metadata_positions), c(1:2, 5:6, 63:73, 94, 96:105, 107:120))
  expect_equal(unlist(u$import$rename_metadata$positions), c(1:2, 79:80))
  expect_equal(unlist(u$integrate$drop_metadata_positions), c(32:38, 41:58, 74:77))
})

test_that("cluster merges run in order, as consecutive RenameIdents calls", {
  steps <- u$annotate$tumor$cluster_merges
  expect_equal(merge_clusters(c("21", "22", "23", "24", "27", "3"), steps), c("5", "1", "21", "5", "3", "3"))
  expect_equal(relabel(c("21", "22", "23", "24", "5"), u$finalize$cluster_merges), c("0", "0", "1", "0", "5"))
})

test_that("subcluster overrides change only the listed subclusters of the listed clusters", {
  ov <- u$annotate$tumor$overrides
  base <- c("Monocytes", "Monocytes", "CD8T", "Low Cycling", "Neutrophils")
  cl <- c("3", "3", "13", "2", "13")
  sc <- c("5", "6", "1", "11", "3")
  expect_equal(apply_subcluster_overrides(base, cl, sc, ov), c("DCs", "Monocytes", "NK cells", "Kupffer Cells", "Neutrophils"))
  expect_error(apply_subcluster_overrides(base, cl[-1], sc, ov), "differ in length")
})

test_that("label tables have the columns and labels of the original tables", {
  common <- u$annotate$common
  tum <- utils::modifyList(common, u$annotate$tumor)
  liv <- utils::modifyList(common, u$annotate$liver)
  meta <- data.frame(cell_id = 1:4, slide_ID_numeric = c(1, 1, 2, 2), row.names = paste0("c", 1:4))
  t1 <- label_table(meta, c("17", "0", "13", "13"), c("Hypoxia CC", "DCs", "CD8T", "NK cells"), tum, common)
  expect_equal(names(t1), c("cell_id", "slide_ID_numeric", "celltype.l1", "celltype.l2", "Area_N_T", "Sub_Cluter"))
  expect_equal(t1$celltype.l2, c("Hypoxia CC", "Dendritic Cells", "T Cells", "NK Cells"))
  expect_equal(t1$celltype.l1, c("Colon Cancer Cells", "Dendritic Cells", "T NK Cells", "T NK Cells"))
  expect_equal(t1$Area_N_T, c("Tumor-Liver Interface", "Tumor", "Tumor", "Tumor"))
  expect_equal(t1$Sub_Cluter, c("T.17", "T.0", "T.13", "T.13"))
  expect_equal(rownames(t1), rownames(meta))
  # liver: the hand-made fixes of the saved table ("Kuffer Cells" -> Kupffer before celltype.l1,
  # CD8T -> T Cells after it)
  t2 <- label_table(meta, c("9", "1", "6", "2"), c("CD8T", "Kupffer Cells", "Kuffer Cells", "Endothelial cells"), liv, common)
  expect_equal(t2$celltype.l2, c("T Cells", "Kupffer Cells", "Kupffer Cells", "Endothelial Cells"))
  expect_equal(t2$celltype.l1, c("T NK Cells", "Kupffer Cells", "Kupffer Cells", "Endothelial Cells"))
  expect_true(all(c(t1$celltype.l2, t2$celltype.l2) %in% unlist(u$finalize$celltype_l2_levels)))
  expect_equal(t2$Area_N_T, c("Tumor-Liver Interface", "Liver", "Liver", "Liver"))
  expect_equal(t2$Sub_Cluter, c("N.9", "N.1", "N.6", "N.2"))
})

test_that("niches, compartments, true cell types and celltype.l3 follow the rules", {
  s <- u$finalize
  n <- niche_ids(c("niche1", "niche5", "niche9", "niche8"), s$niche_map, s$niche_levels)
  expect_equal(as.character(n), c("T7", "L1", "T1", "L2"))
  expect_equal(levels(n), unlist(s$niche_levels))
  expect_error(niche_ids("niche11", s$niche_map, s$niche_levels), "Unmapped")
  expect_equal(compartment_of(c("niche5", "niche8", "niche1"), u$integrate$liver_niches), c("liver", "liver", "tumor"))
  rules <- s$tumor_object$celltype_clusters
  expect_equal(true_celltype(c("High Cycling", "High Cycling", "T Cells", NA), c("14", "2", "11", "11"), rules),
               c("High Cycling", "Mixed", "T Cells", "Mixed"))
  meta <- data.frame(Area_N_T = c("Tumor", "Liver", "Tumor-Liver Interface", "Tumor", "Tumor"),
                     NicheID = c("T1", "T2", "T3", "L1", "T5"),
                     celltype.l2 = c("Hypoxia CC", "Hypoxia CC", "B Cells", "Hypoxia CC", "Monocytes"),
                     ClusterID = c("2", "2", "16", "2", "5"), row.names = paste0("c", 1:5))
  expect_equal(tumor_object_cells(meta, s$tumor_object), c("c1", "c5"))
  l2 <- factor(c("High Cycling", "Monocytes", "Hypoxia CC"), levels = unlist(s$celltype_l2_levels))
  l3 <- celltype_l3(l2, unlist(s$cancer_subtypes), s$analysis_object$l3_join)
  expect_equal(as.character(l3), c("Colon Cancer Cells", "Monocytes", "Colon Cancer Cells"))
  expect_equal(levels(l3), c("Colon Cancer Cells", "Monocytes"))
})

test_that("transcript files: per FOV, SVM class 0 filtered, counts rebuilt", {
  d <- tempfile("up"); dir.create(d)
  tx <- data.table::data.table(transcript_id = 1:6, cell = c("a", "a", "b", "c", "c", "c"), x_global_px = 1, y_global_px = 1,
                               z = 0, target = c("g1", "g2", "g1", "g1", "g1", "g2"), fov = c(1, 1, 1, 2, 2, 2))
  info <- write_per_fov_transcripts(tx, file.path(d, "perFOV"))
  expect_equal(info$fov, c(1, 2))
  expect_true(all(file.exists(info$file_path)))
  flag <- file.path(d, "flag"); dir.create(flag)
  for (i in 1:2) data.table::fwrite(data.table::data.table(UMI_transID = c("1", "2"), SVM_class = c(0, 1)), file.path(flag, paste0(i, "_flagged_transDF.csv")))
  f <- filter_svm_class0(info, flag, file.path(d, "filtered"))
  expect_true(attr(f, "fov_equals_row"))
  expect_equal(nrow(data.table::fread(f$file_path[1])), 1L)
  info2 <- info; info2$fov <- c(5, 6)
  expect_false(attr(filter_svm_class0(info2, flag, file.path(d, "filtered2")), "fov_equals_row"))
  up <- file.path(d, "upd"); dir.create(up)
  data.table::fwrite(data.table::data.table(updated_cellID = c("a", "a", "b"), target = c("g1", "g1", "g2")), file.path(up, "1_updated_transDF.csv"))
  data.table::fwrite(data.table::data.table(updated_cellID = c("a", "c", ""), target = c("g1", "g2", "g2")), file.path(up, "2_updated_transDF.csv"))
  m <- gene_by_cell_from_transcripts(up)
  expect_equal(m["g1", "a"], 3)
  expect_equal(m["g2", "b"], 1)
  expect_equal(m["g2", "c"], 1)
  expect_equal(sum(m), 5)
  expect_error(gene_by_cell_from_transcripts(file.path(d, "perFOV")), "No files")
})

test_that("mean_profiles gives the mean counts per cell type", {
  x <- Matrix::Matrix(matrix(c(1, 3, 0, 2, 4, 6), 3, 2, dimnames = list(NULL, c("g1", "g2"))), sparse = TRUE)
  p <- mean_profiles(x, c("A", "A", "B"))
  expect_equal(p["A", "g1"], 2); expect_equal(p["B", "g2"], 6)
})

test_that("upstream outputs are never replaced and options are checked", {
  withr_root <- tempfile("root"); dir.create(file.path(withr_root, "config"), recursive = TRUE)
  file.copy(file.path(root, "config", "params.yml"), file.path(withr_root, "config"))
  p <- list(legacy_root = tempdir(), results_dir = "results")
  f <- upstream_out("01_reference", "x.rds", root = withr_root, paths = p)
  writeLines("x", f)
  expect_error(upstream_out("01_reference", "x.rds", root = withr_root, paths = p), "not replaced")
  expect_equal(upstream_args(c("KOKOM1", "--check"))$positional, "KOKOM1")
  expect_true(upstream_args(c("--from-legacy"))$from_legacy)
  expect_error(upstream_args("--force"), "Unknown option")
})

test_that("the upstream scripts parse and declare provenance", {
  for (f in c(file.path("scripts", c("01_reference.R", "02_import_slide.R", "03_fastreseg.R", "04_integrate.R",
                                     "05_annotate.R", "06_finalize.R", "06c_myeloid_object.R")),
              "tools/verify_upstream_lineage.R")) {
    expect_silent(parse(file.path(root, f)))
    if (startsWith(f, "scripts/")) expect_true(any(grepl("PROVENANCE", readLines(file.path(root, f), n = 3))), info = f)
  }
})
