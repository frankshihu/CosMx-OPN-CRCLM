root <- pipeline_root()
source(file.path(root, "R", "descriptive.R"))

test_that("composition_table reproduces prop.table(table(), margin = 1), dropping off-level values", {
  set.seed(2)
  g <- factor(sample(c("A", "B", "C"), 200, TRUE), levels = c("A", "B", "C", "D"))
  k <- sample(c("x", "y", "z", "q"), 200, TRUE)
  dt <- data.table::data.table(g = g, k = k)
  lv <- c("z", "x", "y")                          # "q" is off-level and dropped, as factor() would
  ref <- as.data.frame(prop.table(table(dt$g, factor(dt$k, levels = lv)), margin = 1))
  got <- composition_table(dt, "g", "k", cat_levels = lv)
  m <- merge(data.table::as.data.table(ref)[, .(g = as.character(Var1), category = as.character(Var2), Freq)],
             got, by = c("g", "category"))
  expect_equal(nrow(m), 4 * 3)                    # unused group level "D" is reported
  expect_identical(m$Freq, m$percent)             # bit-identical, NaN for the empty group
  expect_true(all(is.nan(got[g == "D", percent])))
})

test_that("within_group_composition matches prop.table(margin = 2)", {
  set.seed(3)
  dt <- data.table::data.table(ct = sample(letters[1:5], 300, TRUE), niche = sample(c("T1", "T2", "L1"), 300, TRUE))
  ref <- data.table::as.data.table(as.data.frame(prop.table(table(dt$ct, dt$niche), margin = 2)))
  got <- within_group_composition(dt, cat_col = "ct", group_col = "niche")
  m <- merge(ref[, .(category = as.character(Var1), niche = as.character(Var2), Freq)], got, by = c("category", "niche"))
  expect_equal(nrow(m), nrow(ref))
  expect_identical(m$Freq, m$percent)
})

test_that("tumor_nodule_cells flags misspelled exclusions", {
  md <- data.table::data.table(NicheID = c("T1", "L1", "T2"), celltype.l2 = c("Kupffer Cells", "Hepatocytes", "T Cells"))
  expect_error(tumor_nodule_cells(md, "NicheID", "celltype.l2", "L1", c("Kuffler Cells")), "not present")
  expect_message(x <- tumor_nodule_cells(md, "NicheID", "celltype.l2", "L1", c("Kuffler Cells"), strict = FALSE), "Kuffler")
  expect_equal(nrow(x), 2)                        # the typo keeps the Kupffer cell
  expect_equal(nrow(tumor_nodule_cells(md, "NicheID", "celltype.l2", "L1", "Kupffer Cells")), 1)
})

test_that("top_markers matches dplyr::top_n (ties kept, row order kept)", {
  skip_if_not_installed("dplyr")
  set.seed(4)
  m <- data.table::data.table(cluster = rep(c("a", "b"), each = 12), gene = paste0("g", 1:24),
                              avg_log2FC = round(runif(24), 1))
  ref <- as.data.frame(dplyr::top_n(dplyr::group_by(as.data.frame(m), cluster), n = 3, wt = avg_log2FC))
  got <- top_markers(m, 3, "avg_log2FC")
  expect_identical(got$gene, ref$gene)
})

test_that("transcript source shares sum to one within each group", {
  cells <- data.table::data.table(niche = c("T1", "T1", "T1", "T2"), ct = c("a", "b", "b", "a"))
  tab <- transcript_source_table(cells, c(2, 1, 1, 0), c(10, 10, 20, 5), by = c("niche", "ct"))
  add_source_shares(tab, "niche")
  expect_equal(tab[niche == "T1", sum(share_of_gene_counts)], 1)
  expect_equal(tab[niche == "T1" & ct == "b", c(gene_counts, n_cells_detected, cpm)], c(2, 2, 1e6 * 2 / 30))
  expect_true(is.nan(tab[niche == "T2", share_of_gene_counts]))
})

test_that("summarize_mouse_values skips mice without cells", {
  tab <- data.table::data.table(k = "x", condition = "A", fraction = c(0.1, 0.3, NaN))
  s <- summarize_mouse_values(tab, by = c("k", "condition"), value = "fraction")
  expect_equal(c(s$n_mice, s$n_mice_without_cells, s$mean, s$median), c(2, 1, 0.2, 0.2))
})


test_that("niche_identity compares each mouse with the other mice only", {
  set.seed(4)
  types <- paste0("ct", 1:6)
  base <- list(T1 = c(60, 20, 10, 5, 3, 2), T2 = c(5, 10, 15, 20, 25, 25), T3 = c(30, 5, 40, 5, 15, 5))
  comp <- data.table::rbindlist(lapply(paste0("m", 1:4), function(m) data.table::rbindlist(lapply(names(base), function(n)
    data.table::data.table(mouse_id = m, NicheID = n, celltype.l2 = types, n_cells = as.numeric(rmultinom(1, 2000, base[[n]])))))))
  comp[mouse_id == "m4" & NicheID == "T3", n_cells := c(10, 5, 5, 0, 0, 0)]        # 20 cells: below the cut-off
  comp <- rbind(comp, data.table::data.table(mouse_id = "m1", NicheID = "T4", celltype.l2 = types,
                                             n_cells = c(20, 20, 2000, 20, 20, 20)))      # a niche found in one mouse only
  ni <- niche_identity(comp, niches = paste0("T", 1:4), min_cells = 300)
  expect_equal(nrow(ni$by_mouse), 4 + 4 + 3 + 1)
  expect_false(any(ni$by_mouse$mouse_id == "m4" & ni$by_mouse$NicheID == "T3"))
  expect_true(all(ni$by_mouse[NicheID != "T4", matched]))
  expect_true(is.na(ni$by_mouse[NicheID == "T4", r_own_niche]) && is.na(ni$by_mouse[NicheID == "T4", matched]))
  # by hand: m1's T1 against the mean T1 profile of m2-m4
  prof <- function(m, n) { v <- comp[mouse_id == m & NicheID == n, n_cells]; v / sum(v) }
  ref <- (prof("m2", "T1") + prof("m3", "T1") + prof("m4", "T1")) / 3
  expect_equal(ni$by_mouse[mouse_id == "m1" & NicheID == "T1", r_own_niche], cor(prof("m1", "T1"), ref))
  expect_equal(ni$summary[NicheID == "T3", n_mice], 3L)
  expect_false("T4" %in% ni$summary$NicheID)
})

test_that("signature_tests: Wilcoxon of each group against the reference, ggpubr labels", {
  set.seed(4)
  g <- rep(c("WTt-WTm", "WTt-KOm", "KOt-WTm", "KOt-KOm"), each = 300)
  x <- rnorm(1200) + ifelse(g == "KOt-KOm", -0.5, 0) + ifelse(g == "WTt-KOm", -0.01, 0)
  r <- signature_tests(x, g, "WTt-WTm", c("WTt-WTm", "WTt-KOm", "KOt-WTm", "KOt-KOm"))
  expect_equal(r$group, c("WTt-WTm", "WTt-KOm", "KOt-WTm", "KOt-KOm"))
  expect_true(is.na(r[group == "WTt-WTm", p_value]) && r[group == "WTt-WTm", label] == "")
  p <- wilcox.test(x[g == "KOt-KOm"], x[g == "WTt-WTm"], exact = FALSE)$p.value
  expect_equal(r[group == "KOt-KOm", p_value], p)
  expect_equal(r[group == "KOt-KOm", label], "****")
  expect_equal(r[group == "KOt-KOm", median_difference], median(x[g == "KOt-KOm"]) - median(x[g == "WTt-WTm"]))
  expect_equal(r$p_bh[-1], p.adjust(r$p_value[-1], "BH"))
  expect_error(signature_tests(x, g, "none"), "reference")
})
