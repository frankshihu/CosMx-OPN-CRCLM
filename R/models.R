# Mouse-level statistical models for the 2 x 2 (tumor Spp1 x host Spp1) design.
# Functions only: sourcing this file has no side effects.
# Ported from Rscripts/figure6k_apoptosis_mouse_revision_2026.R and
# figure6k_apoptosis_sensitivity_2026.R (R1 revision); numerical steps unchanged.
#
# Every row of a design is one mouse. Cells and FOVs never enter as replicates.

CONDITION_LEVELS_DEFAULT <- c("WTt-WTm", "WTt-KOm", "KOt-WTm", "KOt-KOm")

#' No-intercept four-group design. Columns use syntactic aliases
#' (WTt.WTm, ...) because limma::makeContrasts needs valid names.
condition_design <- function(conditions, row_ids, levels = CONDITION_LEVELS_DEFAULT) {
  group <- factor(as.character(conditions), levels = levels)
  if (anyNA(group)) stop("Unknown condition label(s)")
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- make.names(levels)
  rownames(design) <- row_ids
  if (qr(design)$rank != ncol(design)) stop("Design matrix is not full rank")
  design
}

#' The seven prespecified factorial contrasts (simple effects, marginal
#' effects and the interaction).
factorial_contrasts <- function(design) {
  limma::makeContrasts(
    `Host OPN KO-WT | tumor WT` = WTt.KOm - WTt.WTm,
    `Host OPN KO-WT | tumor KO` = KOt.KOm - KOt.WTm,
    `Host OPN marginal KO-WT` = (WTt.KOm + KOt.KOm - WTt.WTm - KOt.WTm) / 2,
    `Tumor OPN KO-WT | host WT` = KOt.WTm - WTt.WTm,
    `Tumor OPN KO-WT | host KO` = KOt.KOm - WTt.KOm,
    `Tumor OPN marginal KO-WT` = (KOt.WTm + KOt.KOm - WTt.WTm - WTt.KOm) / 2,
    `Tumor-by-host interaction` = (KOt.KOm - KOt.WTm) - (WTt.KOm - WTt.WTm),
    levels = design
  )
}

#' edgeR quasi-likelihood fit: filterByExpr, TMMwsp, robust dispersion and QL.
#'
#' @param counts genes x mice integer matrix (columns = rownames(design)).
#' @param required_genes genes that must survive filterByExpr (else stop).
#' @return list(y = normalized DGEList, fit = DGEGLM, keep = logical filter).
fit_edger_ql <- function(counts, design, required_genes = character(0), samples = NULL) {
  if (!identical(colnames(counts), rownames(design))) stop("Count columns do not match design rows")
  y0 <- if (is.null(samples)) edgeR::DGEList(counts = counts) else
    edgeR::DGEList(counts = counts, samples = as.data.frame(samples))
  keep <- edgeR::filterByExpr(y0, design = design)
  lost <- required_genes[!keep[match(required_genes, rownames(y0))]]
  if (length(lost)) stop("Required gene(s) failed filterByExpr: ", paste(lost, collapse = ", "))
  y <- y0[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::normLibSizes(y, method = "TMMwsp")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  list(y = y, fit = fit, keep = keep)
}

#' One QL contrast, reported for a prespecified gene family.
#'
#' Adds: FDR across all retained genes (FDR_panelwide), QL-based 95% CI
#' (logFC +/- t(0.975, df.total) * |logFC| / sqrt(F)) and BH q within the family.
ql_contrast <- function(fit, contrast, contrast_name, genes) {
  qlf <- edgeR::glmQLFTest(fit, contrast = contrast)
  tab_all <- data.table::as.data.table(edgeR::topTags(qlf, n = Inf, sort.by = "none")$table,
                                       keep.rownames = "gene")
  tab_all[, FDR_panelwide := stats::p.adjust(PValue, method = "BH")]
  ans <- tab_all[match(genes, gene)]
  if (anyNA(ans$gene)) stop("A family gene is missing from the edgeR result")
  df_total <- qlf$df.total[match(ans$gene, rownames(qlf$table))]
  se <- data.table::fifelse(is.finite(ans$F) & ans$F > 0, abs(ans$logFC) / sqrt(ans$F), NA_real_)
  crit <- stats::qt(0.975, df = df_total)
  ans[, `:=`(
    contrast = contrast_name,
    df_total = df_total,
    se_ql = se,
    conf_low_95 = logFC - crit * se,
    conf_high_95 = logFC + crit * se,
    q_BH_family = stats::p.adjust(PValue, method = "BH")
  )]
  ans[]
}

#' All factorial contrasts for a gene family, ordered by contrast then gene.
ql_all_contrasts <- function(fit, design, genes) {
  cm <- factorial_contrasts(design)
  res <- data.table::rbindlist(lapply(colnames(cm), function(k) ql_contrast(fit, cm[, k], k, genes)))
  res[, gene := factor(gene, levels = genes)]
  data.table::setorder(res, contrast, gene)
  res[, gene := as.character(gene)]
  res[]
}

#' HC3-robust OLS contrast on one per-mouse response (e.g. log2 CPM).
#'
#' Model: response ~ tumor_spp1 * host_spp1 (treatment coding, WT reference).
#' With equal weighting, the host marginal effect is the host coefficient plus
#' half the interaction; likewise for tumor.
hc3_contrast <- function(d, response, effect = c("host_marginal", "tumor_marginal", "interaction")) {
  effect <- match.arg(effect)
  d <- data.table::copy(d)
  d[, tumor_spp1 := factor(as.character(tumor_spp1), levels = c("WT", "KO"))]
  d[, host_spp1 := factor(as.character(host_spp1), levels = c("WT", "KO"))]
  fit <- stats::lm(stats::as.formula(paste(response, "~ tumor_spp1 * host_spp1")), data = d)
  X <- stats::model.matrix(fit)
  h <- stats::hatvalues(fit)
  bread <- solve(crossprod(X))
  meat <- crossprod(X, X * (stats::residuals(fit)^2 / (1 - h)^2))
  V <- bread %*% meat %*% bread
  L <- stats::setNames(rep(0, ncol(X)), colnames(X))
  switch(effect,
         host_marginal = { L["host_spp1KO"] <- 1; L["tumor_spp1KO:host_spp1KO"] <- 0.5 },
         tumor_marginal = { L["tumor_spp1KO"] <- 1; L["tumor_spp1KO:host_spp1KO"] <- 0.5 },
         interaction = { L["tumor_spp1KO:host_spp1KO"] <- 1 })
  est <- as.numeric(crossprod(L, stats::coef(fit)))
  se <- sqrt(as.numeric(t(L) %*% V %*% L))
  rdf <- stats::df.residual(fit)
  tval <- est / se
  crit <- stats::qt(0.975, df = rdf)
  data.table::data.table(
    effect = effect, estimate = est, se_HC3 = se,
    conf_low_95 = est - crit * se, conf_high_95 = est + crit * se,
    t_HC3 = tval, residual_df = rdf,
    p_HC3 = 2 * stats::pt(abs(tval), df = rdf, lower.tail = FALSE),
    n_mice = nrow(d)
  )
}

#' Leave-one-mouse-out refits of the full edgeR QL pipeline for one contrast.
#'
#' @param manifest per-mouse table with mouse_id and condition, in the column
#'   order of `counts`.
leave_one_mouse_out <- function(counts, manifest, genes,
                                contrast_name = "Host OPN marginal KO-WT",
                                levels = CONDITION_LEVELS_DEFAULT) {
  if (!identical(colnames(counts), manifest$mouse_id)) stop("Count columns do not match manifest")
  data.table::rbindlist(lapply(seq_len(nrow(manifest)), function(i) {
    keep <- setdiff(seq_len(nrow(manifest)), i)
    m <- manifest[keep]
    design <- condition_design(m$condition, m$mouse_id, levels)
    f <- fit_edger_ql(counts[, keep, drop = FALSE], design, required_genes = genes)
    ans <- ql_contrast(f$fit, factorial_contrasts(design)[, contrast_name], contrast_name, genes)
    ans[, `:=`(omitted_mouse_id = manifest$mouse_id[[i]],
               omitted_condition = as.character(manifest$condition[[i]]),
               n_mice = length(keep))]
    ans[]
  }))
}

#' Stability summary of leave-one-mouse-out results, per gene.
summarize_lomo <- function(lomo) {
  lomo[, .(
    min_logFC = min(logFC), max_logFC = max(logFC),
    min_conf_low_95 = min(conf_low_95), max_conf_high_95 = max(conf_high_95),
    min_p = min(PValue), max_p = max(PValue),
    min_q_BH_family = min(q_BH_family), max_q_BH_family = max(q_BH_family),
    all_effects_same_direction = data.table::uniqueN(sign(logFC)) == 1L,
    all_95CI_exclude_zero = all(conf_low_95 > 0 | conf_high_95 < 0),
    all_q_below_0_05 = all(q_BH_family < 0.05)
  ), by = gene]
}
