root <- pipeline_root()
for (f in c("metadata.R", "pseudobulk.R", "models.R", "spatial_graph.R")) source(file.path(root, "R", f))

test_that("join_mouse_ids maps cells on Sample_ID + fov and rejects unmapped cells", {
  fm <- data.table::data.table(
    fov_id = c("S1__1", "S1__2"), slide_id = "S1", fov = 1:2,
    mouse_id = c("WTt-WTm__1", "WTt-KOm__5"), Sample_ID = c("WTt-WTm", "WTt-KOm"),
    tissue_id = c(1L, 5L), condition = factor(c("WTt-WTm", "WTt-KOm"), levels = CONDITION_LEVELS_DEFAULT),
    tumor_spp1 = factor("WT", levels = c("WT", "KO")), host_spp1 = factor(c("WT", "KO"), levels = c("WT", "KO")))
  md <- data.table::data.table(SampleID = c("WTt-KOm", "WTt-WTm"), fov = c(2L, 1L))
  join_mouse_ids(md, fm)
  expect_equal(md$mouse_id, c("WTt-KOm__5", "WTt-WTm__1"))
  bad <- data.table::data.table(SampleID = "WTt-WTm", fov = 2L)
  expect_error(join_mouse_ids(bad, fm), "absent from fov_map")
})

test_that("pseudobulk sums raw counts per group and rejects normalized data", {
  m <- Matrix::sparseMatrix(i = c(1, 1, 2, 2), j = c(1, 2, 2, 3), x = c(1, 2, 3, 4), dims = c(2, 3),
                            dimnames = list(c("g1", "g2"), paste0("c", 1:3)))
  pb <- pseudobulk_counts(m, 1:3, c("a", "a", "b"), c("a", "b"))
  expect_equal(unname(pb), matrix(c(3L, 3L, 0L, 4L), 2))
  expect_equal(unname(detection_counts(m, "g2", 1:3, c("a", "a", "b"), c("a", "b"))), matrix(c(1, 1), 1))
  m2 <- m; m2@x <- m2@x + 0.5
  expect_error(pseudobulk_counts(m2, 1:3, c("a", "a", "b"), c("a", "b")), "non-negative integers")
})

test_that("factorial contrasts have the expected coefficients", {
  d <- condition_design(rep(CONDITION_LEVELS_DEFAULT, each = 2), paste0("m", 1:8))
  cm <- factorial_contrasts(d)
  expect_equal(unname(cm[, "Host OPN marginal KO-WT"]), c(-0.5, 0.5, -0.5, 0.5))
  expect_equal(unname(cm[, "Tumor-by-host interaction"]), c(1, -1, -1, 1))
  expect_error(condition_design(c("WTt-WTm", "bad"), c("a", "b")), "Unknown condition")
})

test_that("HC3 host-marginal estimate equals the difference of group-mean averages", {
  set.seed(1)
  d <- data.table::data.table(condition = rep(CONDITION_LEVELS_DEFAULT, times = c(4, 5, 4, 4)))
  d[, `:=`(tumor_spp1 = sub("t-.*", "", condition), host_spp1 = sub(".*-(..)m", "\\1", condition),
           y = rnorm(.N) + (condition %in% c("WTt-KOm", "KOt-KOm")))]
  mu <- d[, mean(y), by = condition]
  g <- setNames(mu$V1, mu$condition)
  expected <- ((g[["WTt-KOm"]] + g[["KOt-KOm"]]) - (g[["WTt-WTm"]] + g[["KOt-WTm"]])) / 2
  r <- hc3_contrast(d, "y", "host_marginal")
  expect_equal(r$estimate, expected, tolerance = 1e-10)
  expect_equal(r$residual_df, 13L)
})

test_that("radius graph has no hidden k cap and uses micrometres", {
  md <- data.table::data.table(x_slide_mm = c(rep(1, 15), 1.5), y_slide_mm = c(seq(0, 0.014, by = 0.001), 1),
                               fov_id = "S1__1")
  xy <- coords_um(md)
  expect_equal(unname(xy[2, "y_um"] - xy[1, "y_um"]), 1)
  e <- build_graph(xy, list(type = "radius", radius_um = 40))
  expect_equal(nrow(e), choose(15, 2))            # all 15 clustered cells connected, >9 neighbours each
  expect_false(any(e$i == 16L | e$j == 16L))       # the far cell is isolated
})

test_that("graphs never cross FOV boundaries", {
  md <- data.table::data.table(x_slide_mm = c(1, 1.001, 1, 1.001), y_slide_mm = 1,
                               fov_id = c("S1__1", "S1__1", "S1__2", "S1__2"))
  e <- build_graph_by_fov(md, list(type = "radius", radius_um = 40))
  expect_equal(nrow(e), 2L)
  expect_true(all(md$fov_id[e$i] == md$fov_id[e$j]))
  k <- build_graph_by_fov(md, list(type = "knn", k = 6, max_distance_um = 40))
  expect_true(all(md$fov_id[k$i] == md$fov_id[k$j]))
})

source(file.path(root, "R", "colocalization.R"))

test_that("pair counting and analytic expectations match hand calculations (legacy internal tests)", {
  xy <- rbind(c(0, 0), c(0, 1), c(1, 0), c(1, 1))
  e <- build_radius_edges(xy, 1.01)                         # 4 edges of a unit square
  expect_equal(nrow(e), 4L)
  labels <- c(1L, 1L, 2L, 2L)
  tp <- data.table::data.table(pair_id = "A__B", A_code = 1L, B_code = 2L)
  expect_equal(observed_pair_counts(labels, e, tp, K = 2L), 2)
  expect_equal(expected_pair_counts(labels, rep("all", 4), e, tp), 8 / 3, tolerance = 1e-10)
  ap <- all_pair_table(c("A", "B"))
  obs <- observed_pair_counts(labels, e, ap, K = 2L)
  ex <- expected_all_pairs(labels, nrow(e), ap, K = 2L)
  expect_equal(obs[ap$A_code == 1 & ap$B_code == 1], 1)
  expect_equal(ex[ap$A_code == 1 & ap$B_code == 1], 2 / 3, tolerance = 1e-10)
  expect_equal(ex[ap$A_code == 1 & ap$B_code == 2], 8 / 3, tolerance = 1e-10)
})

test_that("stratified permutation only shuffles within strata", {
  set.seed(3)
  lab <- c(1L, 2L, 3L, 4L, 5L, 6L)
  st <- c("a", "a", "a", "b", "b", "b")
  p <- permute_within_strata(lab, st)
  expect_setequal(p[1:3], 1:3)
  expect_setequal(p[4:6], 4:6)
})

test_that("empirical p-value is (1 + extreme) / (n + 1)", {
  perm <- matrix(c(0, 1, 2, 3, 4), ncol = 1)               # mean 2
  expect_equal(empirical_p(perm, 4), (1 + 2) / 6)          # |0-2|, |4-2| >= 2
})

test_that("index-fixed null keeps the index cells, counts each edge once and has the hand-calculated expectation", {
  # two fields; field 1: cells 1-4 (types 1,2,3,3), field 2: cells 5-7 (types 1,2,2)
  lab <- c(1L, 2L, 3L, 3L, 1L, 2L, 2L); field <- c(1L, 1L, 1L, 1L, 2L, 2L, 2L)
  edges <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(5, 6), c(5, 7))
  set.seed(4)
  r <- index_fixed_null(lab, field, edges, 3L, 199L)
  expect_true(all(is.na(diag(r$z))))
  expect_equal(r$observed[1, 2], 3); expect_equal(r$observed[2, 1], 3)          # edges 1-2, 5-6, 5-7
  expect_equal(r$observed[1, 3], 1); expect_equal(r$observed[2, 3], 1)
  # index type 1: field 1 has 2 edges to the 3 other cells (one of type 2), field 2 has 2 edges to 2 cells of type 2
  expect_equal(r$expected[1, 2], 2 * 1 / 3 + 2)
  expect_equal(r$expected[1, 3], 2 * 2 / 3)
  expect_equal(r$perm_mean[1, 2] + r$perm_mean[1, 3], 4)                        # the index cells' edges are conserved
  expect_equal(r$perm_mean[1, 2], r$expected[1, 2], tolerance = 0.1)
})

test_that("the pooled heat-map matrix is symmetric, in the requested order, and leaves same-type pairs out on request", {
  source(file.path(root, "R", "plot_colocalization.R"))
  tab <- data.table::data.table(niche_id = "T6", cell_type_A = c("A", "A", "B", "A", "B", "C"), cell_type_B = c("B", "C", "C", "A", "B", "C"),
                                estimable = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE), v = c(1, 2, 3, 9, 9, 9))
  m <- pooled_coloc_matrix(tab, "T6", "v", order = c("C", "A", "B"), same_type = FALSE)
  expect_equal(rownames(m), c("C", "A", "B"))
  expect_true(isSymmetric(m))
  expect_equal(m["A", "B"], 1); expect_equal(m["C", "A"], 2)
  expect_true(is.na(m["B", "C"]))                                  # not estimable
  expect_true(all(is.na(diag(m))))
  expect_equal(unname(diag(pooled_coloc_matrix(tab, "T6", "v"))), c(9, 9, 9))
})
