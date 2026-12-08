root <- pipeline_root()
source(file.path(root, "R", "integrity.R"))

mk <- function() Matrix::sparseMatrix(i = c(1, 2, 2, 3), j = c(1, 1, 2, 3), x = c(1, 3, 2, 5), dims = c(3, 3),
                                      dimnames = list(paste0("g", 1:3), paste0("c", 1:3)))

test_that("sparse_integrity flags non-integer, negative and NA values", {
  m <- mk()
  expect_true(sparse_integrity(m)$structure_valid)
  m@x[2] <- 2.5; m@x[3] <- -1; m@x[4] <- NA
  s <- sparse_integrity(m)
  expect_equal(c(s$n_non_integer, s$n_negative, s$n_na), c(1, 1, 1))
})

test_that("normalization_consistency recognizes LogNormalize and localizes damaged cells", {
  cnt <- mk()
  dat <- cnt; cs <- Matrix::colSums(cnt)
  dat@x <- log1p(cnt@x / rep(cs, diff(cnt@p)) * 1e4)
  r <- normalization_consistency(cnt, dat, "LogNormalize")
  expect_equal(r$n_mismatch, 0L)
  expect_gt(normalization_consistency(cnt, dat, "log1p")$n_mismatch, 0)
  dat@x[3] <- dat@x[3] + 0.5                      # one damaged value in cell 2
  r2 <- normalization_consistency(cnt, dat, "LogNormalize")
  expect_equal(c(r2$n_mismatch, r2$n_cells_mismatch), c(1L, 1L))
  expect_equal(normalization_consistency(cnt, cnt, "none")$n_mismatch, 0L)
})

test_that("compare_count_matrices and compare_metadata use shared genes/cells only", {
  a <- mk(); b <- mk()[, 2:3]; b[3, 2] <- 6
  r <- compare_count_matrices(a, b)
  expect_equal(c(r$cells_shared, r$n_entries_differ, r$n_cells_differ, r$max_abs_diff), c(2, 1, 1, 1))
  ma <- data.frame(k = c("x", "y", NA), v = c(1, 2, 3), row.names = paste0("c", 1:3))
  mb <- data.frame(k = factor(c("y", NA)), v = c(2, 4), row.names = c("c2", "c3"))
  m <- compare_metadata(ma, mb)
  expect_equal(m[column == "k", n_mismatch], 0L)
  expect_equal(m[column == "v", c(n_mismatch, max_abs_diff)], c(1, 1))
})

test_that("read_frozen_rds stops on a checksum failure instead of returning the object", {
  source(file.path(root, "R", "io.R"))
  f <- tempfile(fileext = ".rds"); saveRDS(list(a = rnorm(1e4)), f)
  expect_silent(suppressMessages(x <- read_frozen_rds(f)))
  sz <- file.size(f); con <- file(f, "r+b"); seek(con, sz - 8, rw = "write"); writeBin(as.raw(c(0, 0, 0, 0)), con); close(con)
  expect_error(suppressMessages(read_frozen_rds(f)), "Damaged read")
})
