root <- pipeline_root()
source(file.path(root, "R", "trajectory.R"))

toy <- function() {
  set.seed(3)
  lab <- factor(rep(c("M1 like Macrophages", "M2 like Macrophages", "Monocytes"), each = 200),
                levels = c("M1 like Macrophages", "M2 like Macrophages", "Monocytes"))
  x <- cbind(c(rnorm(200, 10), rnorm(200, 5), rnorm(200, 0)), rnorm(600))
  rownames(x) <- paste0("c", 1:600)
  list(x = x, lab = lab)
}

test_that("run_slingshot orders a linear toy trajectory from the root", {
  skip_if_not_installed("slingshot")
  t <- toy()
  f <- run_slingshot(t$x, t$lab, "Monocytes")
  expect_equal(nrow(f$lineages), 1L)
  expect_equal(f$lineages$path, "Monocytes -> M2 like Macrophages -> M1 like Macrophages")
  med <- tapply(f$pseudotime[, 1], t$lab, median)
  expect_true(med["Monocytes"] < med["M2 like Macrophages"] && med["M2 like Macrophages"] < med["M1 like Macrophages"])
  expect_equal(dim(f$dist), c(600L, 1L))
})

test_that("average_pseudotime weights lineages and keeps NA for unassigned cells", {
  pt <- cbind(L1 = c(1, 2, NA), L2 = c(3, NA, NA)); w <- cbind(L1 = c(1, 1, 0), L2 = c(1, 0, 0))
  expect_equal(average_pseudotime(pt, w), c(2, 2, NA))
})

test_that("label_purity and centroid_diagnostics separate well-separated labels", {
  t <- toy()
  p <- label_purity(t$x, t$lab, k = 10, n_query = 300, seed = 1)
  expect_true(all(p$mean_same_label_fraction > 0.9))
  cd <- centroid_diagnostics(t$x, t$lab)$summary
  expect_true(all(cd$fraction_nearest_own_centroid > 0.9))
})

test_that("pseudotime_ties finds cells piled on the curve end", {
  pt <- c(0, 0, 1, 2, 5, 5, 5, 5); lab <- rep(c("a", "b"), each = 4)
  tt <- pseudotime_ties(pt, lab)
  expect_equal(tt$top_ties$pt[1], 5)
  expect_equal(tt$by_label[label == "b", fraction_at_max], 1)
})

test_that("legacy_bin_composition sums to 1 within bins; within_group_bins within groups", {
  set.seed(4); pt <- runif(500, 0, 30); g <- sample(c("A", "B"), 500, TRUE, prob = c(0.8, 0.2))
  lb <- legacy_bin_composition(pt, g, 20)
  expect_true(all(abs(lb[, sum(prop), by = pt_bin]$V1 - 1) < 1e-12))
  ref <- as.data.frame(dplyr::summarize(dplyr::group_by(dplyr::mutate(data.frame(pseudotime = pt, sample = g),
                                                                      pt_bin = cut(pseudotime, breaks = 20)), pt_bin, sample), n = dplyr::n(), .groups = "drop"))
  expect_equal(sum(ref$n), sum(lb$n))
  wb <- within_group_bins(pt, g, 20)
  expect_true(all(abs(wb[, sum(fraction), by = group]$V1 - 1) < 1e-12))
  expect_equal(nrow(wb), 40L)
})

test_that("gam_trend returns a smooth fit on a grid", {
  set.seed(5); x <- runif(400, 0, 30); y <- exp(-x / 5) + rnorm(400, 0, 0.1)
  tr <- gam_trend(x, y, n_grid = 50)
  expect_equal(nrow(tr), 50L)
  expect_true(tr$fit[1] > tr$fit[50])
})
