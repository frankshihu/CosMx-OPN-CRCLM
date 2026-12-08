# Unit tests: drawing helpers of the CellChat panels (R/plot_cellchat.R).
suppressPackageStartupMessages(library(data.table))   # the helpers use data.table syntax
root <- Sys.getenv("COSMX_PIPELINE_ROOT")
for (f in c("config.R", "plotting.R", "plot_cellchat.R")) source(file.path(root, "R", f))

test_that("cellchat_bar_scale follows CellChat's netAnalysis_signalingRole_heatmap", {
  expect_equal(cellchat_bar_scale(c(0.01, 0.1, 0)), c(-1 / log(0.01), -1 / log(0.1), 0))
  # totals >= 1: 1.1 to 1.5 times the largest other value, in the order of the totals
  v <- cellchat_bar_scale(c(0.1, 3, 1, 2))
  m <- -1 / log(0.1)
  expect_equal(v, c(m, 1.5 * m, 1.1 * m, 1.3 * m))
  expect_true(all(is.finite(v)) && all(v >= 0))
  expect_equal(rank(cellchat_bar_scale(c(0.001, 0.2, 0.05))), c(1, 3, 2))   # order kept
})

test_that("keep_order_apart keeps the order of the nodes and the minimum gap", {
  y <- keep_order_apart(y_node = c(1, 0.9, 0.8, -1), y = c(1, 1.05, 0.95, -1), gap = 0.2)
  expect_true(all(diff(y[1:3]) <= -0.2 + 1e-9))
  expect_equal(y[4], -1)
  expect_equal(keep_order_apart(1, 2, 0.5), 2)
})

test_that("celltype_strip draws one tile per cell type in the given colours", {
  skip_if_not_installed("ggplot2")
  cols <- c(A = "#ff0000", B = "#00ff00", C = "#0000ff")
  b <- ggplot2::ggplot_build(celltype_strip(names(cols), cols))
  expect_equal(nrow(b$data[[1]]), 3L)
  expect_equal(toupper(b$data[[1]]$fill), toupper(unname(cols)))
})

test_that("signaling_heatmap: the bars at the right are level with the heatmap rows", {
  skip_if_not_installed("ggplot2"); skip_if_not_installed("patchwork")
  cols <- c(A = "#ff0000", B = "#00ff00", C = "#0000ff")
  r <- data.table::data.table(pathway = rep(paste0("P", 1:6), each = 3), celltype = rep(names(cols), 6),
                              strength = c(0.3, 0.01, 0, 0.05, 0.02, 0.01, 0.001, 0, 0.002, 0.2, 0.1, 0, 0, 0.004, 0.001, 0.01, 0, 0))
  for (axes in c(FALSE, TRUE)) {
    p <- signaling_heatmap(r, names(cols), cols, bar_axes = axes)
    main <- ggplot2::ggplot_build(p[[3]]); right <- ggplot2::ggplot_build(p[[4]])
    expect_equal(main$layout$panel_params[[1]]$y.range, right$layout$panel_params[[1]]$y.range)
    expect_equal(main$layout$panel_params[[1]]$y$get_labels(), right$layout$panel_params[[1]]$y$get_labels())
  }
  expect_equal(p[[2]]$layers[[1]]$aes_params$label, "-1/log(total)")   # named above the bars
})
