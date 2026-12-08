root <- pipeline_root()
source(file.path(root, "R", "insitucor_helpers.R"))

test_that("matrix_long keeps every value with its row, column and their order", {
  M <- matrix(1:6, 2, dimnames = list(c("a", "b"), c("x", "y", "z")))
  d <- matrix_long(M, "celltype", "gene", "v")
  expect_equal(nrow(d), 6L)
  expect_equal(d[celltype == "b" & gene == "z", v], 6L)
  expect_equal(d[gene == "y", gene_order], c(2L, 2L))
  expect_equal(d[celltype == "b", celltype_order], rep(2L, 3))
})

test_that("conditionon_frame returns one row per cell and derives the total-count covariate", {
  md <- data.frame(SampleID = factor(c("A", "B", "A")), nCount_RNA = c(0, 9, 99), row.names = c("c1", "c2", "c3"))
  f <- conditionon_frame(md, c("SampleID", "log_total_counts"))
  expect_identical(rownames(f), rownames(md))
  expect_type(f$SampleID, "character")
  expect_equal(f$log_total_counts, log1p(md$nCount_RNA))
  expect_error(conditionon_frame(md, "not_a_column"), "lacks the conditioning variable")
})

test_that("match_modules pairs each reference module with the module sharing most genes", {
  ref <- data.frame(module = rep(c("m1", "m2", "m3"), c(4, 2, 2)), gene = c("a", "b", "c", "d", "e", "f", "y", "z"))
  new <- data.frame(module = rep(c("n1", "n2"), c(5, 3)), gene = c("a", "b", "c", "q", "r", "d", "e", "f"))
  m <- match_modules(ref, new)
  expect_equal(m$matched_module, c("n1", "n2", NA))
  expect_equal(m$n_shared, c(3L, 2L, 0L))
  expect_equal(m$jaccard, c(3 / 6, 2 / 3, 0))
})

test_that("compare_attribution uses the common cell types and genes only", {
  set.seed(3)
  A <- matrix(runif(20), 4, dimnames = list(paste0("ct", 1:4), paste0("g", 1:5)))
  B <- A[c(3, 1, 2, 4), c(5, 2, 1)]; B <- rbind(B, extra = 0); colnames(B)[1] <- "g5"
  r <- compare_attribution(A, B)
  expect_equal(r$n_shared_genes, 3L); expect_equal(r$n_values, 12L)
  expect_equal(r$spearman, 1); expect_equal(r$fraction_genes_same_top2, 1)
  B2 <- B; B2[c("ct1", "ct2", "ct3", "ct4"), "g1"] <- rev(sort(A[, "g1"]))[rank(A[, "g1"])]
  expect_lt(compare_attribution(A, B2)$fraction_genes_same_top2, 1)
  expect_true(is.na(compare_attribution(A[1:2, ], B)$spearman))
})
