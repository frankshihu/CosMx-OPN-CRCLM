root <- pipeline_root()
for (f in c("plotting.R", "plot_colocalization.R")) source(file.path(root, "R", f))

test_that("row_panels gives every panel its width, one common height, and plotting areas of the requested height at one position", {
  skip_if_not_installed("ggplot2"); skip_if_not_installed("patchwork")
  d <- data.frame(x = c("a long label", "b"), y = 1:2)
  plots <- list(A = ggplot2::ggplot(d, ggplot2::aes(x, y)) + ggplot2::geom_point() +
                  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)),
                B = ggplot2::ggplot(d, ggplot2::aes(y, y, colour = x)) + ggplot2::geom_point() + ggplot2::ggtitle("title") +
                  ggplot2::theme(legend.position = "top"))
  rp <- row_panels(plots, list(B = 30, A = 40), panel_height_mm = 20, gap_mm = 3)
  expect_equal(unname(rp$widths_mm), c(40, 30))                    # in the order of the plots
  expect_equal(rp$row_width_mm, 73)
  expect_gt(rp$height_mm, 20)
  expect_named(rp$panels, c("A", "B"))
  # measured again: the space above and below the plotting area is the same in both panels
  above <- with_measuring_device(vapply(plots, function(p) {
    g <- ggplot2::ggplotGrob(p); t <- g$layout$t[g$layout$name == "panel"]
    sum(grid::convertHeight(g$heights[seq_len(t - 1L)], "mm", valueOnly = TRUE))
  }, 0))
  expect_gt(abs(diff(above)), 1)                                   # the two plots differ on their own ...
  expect_lt(max(above) + 20, rp$height_mm)                         # ... and the common height covers the larger margins
  expect_error(row_panels(plots, list(A = 40), 20), "width is needed")
})

test_that("coloc_triangle_final sizes the panel from the cells and the labels", {
  skip_if_not_installed("patchwork"); skip_if_not_installed("RColorBrewer")
  ct <- c("Type one", "A much longer cell type name", "T Cells", "B")
  m <- matrix(c(NA, 2, -3, 1, 2, NA, 4, 0, -3, 4, NA, 5, 1, 0, 5, NA), 4, dimnames = list(ct, ct))
  a <- coloc_triangle_final(m, "T6", open = TRUE, cell_mm = 2, fontsize = 5)
  b <- coloc_triangle_final(m, "T6", open = TRUE, cell_mm = 4, fontsize = 5)
  expect_gt(a$width_mm, 4 * 2); expect_gt(a$height_mm, 4 * 2)
  expect_equal(b$width_mm - a$width_mm, 4 * 2)                     # only the matrix grows with the cell size
  expect_s3_class(a$plot, "ggplot")                               # a drawable element for save_panel()
  wide <- coloc_triangle_final(m, "T6", open = TRUE, cell_mm = 2, fontsize = 8)
  expect_gt(wide$width_mm, a$width_mm)                             # larger text, wider label column
  expect_no_error(coloc_triangle_final(m, "", z_limit = 3, inner_break = 1, labels = c("B" = 'B^"+"')))
  # a drawn diagonal box moves the column labels down by one cell; left blank, they start in the empty cell
  blank <- coloc_triangle_final(m, "T6", open = TRUE, cell_mm = 2, fontsize = 5, diagonal = "blank")
  for (d in c("grey", "outline", "zero")) expect_equal(coloc_triangle_final(m, "T6", open = TRUE, cell_mm = 2, fontsize = 5, diagonal = d)$height_mm, blank$height_mm + 2)
  expect_equal(a$height_mm, blank$height_mm + 2)                   # grey is the default
  expect_error(coloc_triangle_final(m, diagonal = "yellow"))
})
