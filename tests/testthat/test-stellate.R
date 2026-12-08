root <- pipeline_root()
source(file.path(root, "R", "stellate.R"))

test_that("host_permutation_test matches a brute-force enumeration", {
  set.seed(5)
  dt <- data.table::data.table(tumor_spp1 = rep(c("WT", "KO"), c(9, 8)),
                               host_spp1 = c(rep(c("WT", "KO"), c(4, 5)), rep(c("WT", "KO"), c(4, 4))),
                               value = rnorm(17))
  r <- host_permutation_test(dt, "value")
  s_wt <- dt[tumor_spp1 == "WT"]; s_ko <- dt[tumor_spp1 == "KO"]
  d <- function(v, ko) mean(v[ko]) - mean(v[!ko])
  obs <- mean(c(d(s_wt$value, s_wt$host_spp1 == "KO"), d(s_ko$value, s_ko$host_spp1 == "KO")))
  a <- combn(9, 5, function(i) d(s_wt$value, seq_len(9) %in% i))
  b <- combn(8, 4, function(i) d(s_ko$value, seq_len(8) %in% i))
  null <- as.vector(outer(a, b, function(x, y) (x + y) / 2))
  expect_equal(r$estimate, obs)
  expect_equal(r$n_perm, 126L * 70L)
  expect_equal(r$p, mean(abs(null) >= abs(obs) - 1e-12))
  expect_equal(unname(r$by_stratum["WT"]), d(s_wt$value, s_wt$host_spp1 == "KO"))
})

test_that("a constant shift in host-KO mice gives the smallest attainable p", {
  dt <- data.table::data.table(tumor_spp1 = rep(c("WT", "KO"), c(9, 8)),
                               host_spp1 = c(rep(c("WT", "KO"), c(4, 5)), rep(c("WT", "KO"), c(4, 4))))
  dt[, value := seq_len(.N) * 0.01 + ifelse(host_spp1 == "KO", -10, 0)]
  r <- host_permutation_test(dt, "value")
  expect_lt(r$estimate, -9)
  expect_equal(r$p, 1 / (126 * 70))   # only the observed assignment (the 4-vs-5 stratum has no mirror image)
})

test_that("neighbour_load counts other cells within the radius of the same FOV only", {
  set.seed(7)
  cells <- data.table::data.table(fov_id = rep(c("a", "b"), each = 60), x_um = runif(120, 0, 100),
                                  y_um = runif(120, 0, 100), nCount = rpois(120, 200) + 1, Spp1 = rpois(120, 2))
  q <- seq_len(120) %% 3 == 0
  got <- neighbour_load(cells, q, "Spp1", 20)
  ref <- rbindlist(lapply(which(q), function(i) {
    j <- which(cells$fov_id == cells$fov_id[i] & seq_len(120) != i &
                 sqrt((cells$x_um - cells$x_um[i])^2 + (cells$y_um - cells$y_um[i])^2) <= 20)
    data.table::data.table(row = i, nbr_n = length(j), nbr_gene = sum(cells$Spp1[j]), nbr_total = sum(cells$nCount[j]))
  }))
  expect_equal(got$row, ref$row)
  expect_equal(got$nbr_n, ref$nbr_n)
  expect_equal(got$nbr_gene, ref$nbr_gene)
  expect_equal(got$nbr_total, ref$nbr_total)
})

test_that("nearest_target_distance is FOV-bounded and NA without targets", {
  cells <- data.table::data.table(fov_id = c("a", "a", "a", "b"), x_um = c(0, 3, 10, 0), y_um = c(0, 4, 0, 0))
  d <- nearest_target_distance(cells, query = c(TRUE, FALSE, FALSE, TRUE), target = c(FALSE, TRUE, TRUE, FALSE))
  expect_equal(d$dist_um, c(5, NA))
})

test_that("assign_states applies one Acta2 rule in each compartment", {
  cells <- data.table::data.table(compartment = rep(c("Liver", "Liver", "Tumor", "Tumor"), each = 10),
                                  subcluster = rep(c("N.1", "N.2", "T.1", "T.2"), each = 10),
                                  nCount = 1000, Acta2 = rep(c(1, 10, 0, 5), each = 10))
  st <- assign_states(cells, 40, list(liver_low = "qHSC", liver_high = "aHSC", tumor_low = "lo", tumor_high = "hi"))
  expect_equal(st[order(subcluster), state], c("qHSC", "aHSC", "lo", "hi"))   # 10, 100, 0, 50 per 10k
})

test_that("paired_mouse_test uses only mice with both states", {
  pb <- data.table::data.table(mouse_id = rep(paste0("m", 1:5), each = 2), condition = "c", gene = "g",
                               state = rep(c("A", "B"), 5), n_cells = c(rep(50, 8), 50, 5),
                               per10k = c(10, 1, 20, 2, 30, 3, 40, 4, 50, 5))
  r <- paired_mouse_test(pb, "state", "A", "B", min_cells = 20)
  expect_equal(r$summary$n_mice, 4L)
  expect_equal(r$summary$n_mice_up, 4L)
  expect_equal(r$summary$p_wilcoxon, 0.125)
})

test_that("fov_regions joins neighbouring FOVs and numbers regions from the largest", {
  # a 3 x 2 block, a separate pair, and a single FOV far away (grid step 1)
  cx <- c(0, 1, 2, 0, 1, 2,  10, 11,  30)
  cy <- c(0, 0, 0, 1, 1, 1,   0,  0,   0)
  r <- fov_regions(cx, cy)
  expect_equal(r, c(1, 1, 1, 1, 1, 1, 2, 2, 3))
  expect_equal(fov_regions(5, 5), 1L)
  o <- c(9, 7, 3, 1, 8, 5, 2, 6, 4)                       # order of the FOVs does not matter
  expect_equal(fov_regions(cx[o], cy[o]), r[o])
})
