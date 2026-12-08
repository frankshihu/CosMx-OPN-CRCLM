# CellChat helpers for stage 10.
# Functions only: sourcing this file has no side effects (CellChat must be attached).
# Ported from Rscripts/cellchat_analysis_revision_2026.R (R1 revision) with
# settings taken from params.yml `cellchat`; numerical steps unchanged.
#
# CellChat output is *predicted* ligand-receptor communication from expression,
# curated interactions and (for representative FOVs) spatial proximity. It does
# not demonstrate secretion, receptor activation or a causal mechanism.

#' Pathway-level probabilities that keep array dimensions when only one
#' ligand-receptor pair survives (CellChat 2.2.0 drops a dimension there);
#' otherwise follows CellChat::computeCommunProbPathway.
compute_pathways_robust <- function(object, thresh = 0.05) {
  prob <- object@net$prob
  prob[object@net$pval > thresh] <- 0
  lr_names <- dimnames(prob)[[3]]
  pair_lr <- object@LR$LRsig
  idx <- match(lr_names, rownames(pair_lr))
  if (anyNA(idx)) stop("Could not align CellChat LR probabilities to LR metadata")
  pathway_by_lr <- as.character(pair_lr$pathway_name[idx])
  pathways <- unique(pathway_by_lr)
  mats <- lapply(pathways, function(pw) apply(prob[, , pathway_by_lr == pw, drop = FALSE], c(1, 2), sum))
  pp <- array(0, dim = c(dim(prob)[1], dim(prob)[2], length(pathways)),
              dimnames = list(dimnames(prob)[[1]], dimnames(prob)[[2]], pathways))
  for (i in seq_along(mats)) pp[, , i] <- mats[[i]]
  keep <- vapply(seq_along(pathways), function(i) sum(pp[, , i]) > 0, logical(1))
  pp <- pp[, , keep, drop = FALSE]
  pathways <- pathways[keep]
  if (length(pathways)) {
    ord <- order(vapply(seq_along(pathways), function(i) sum(pp[, , i]), numeric(1)), decreasing = TRUE)
    pp <- pp[, , ord, drop = FALSE]
    pathways <- pathways[ord]
  }
  object@net$LRs <- lr_names[vapply(seq_along(lr_names), function(i) sum(prob[, , i]) > 0, logical(1))]
  object@netP$pathways <- pathways
  object@netP$prob <- pp
  object
}

#' Spatial settings for one FOV: tolerance = median equivalent cell radius
#' (from Area.um2; nearest-neighbour fallback); distance scaling chosen so
#' the minimum scaled inter-group distance equals 1.5.
choose_spatial_parameters <- function(meta, idents, interaction_range = 250, contact_range = 10, k_min = 10) {
  coordinates <- as.matrix(meta[, c("x_um", "y_um"), drop = FALSE])
  rownames(coordinates) <- rownames(meta)
  if ("Area.um2" %in% colnames(meta)) {
    radii <- sqrt(as.numeric(meta$Area.um2) / pi)
    tol <- stats::median(radii[is.finite(radii) & radii > 0], na.rm = TRUE)
  } else {
    nn <- BiocNeighbors::findKNN(coordinates, k = 1, BNPARAM = BiocNeighbors::AnnoyParam(),
                                 get.index = FALSE)$distance[, 1]
    tol <- stats::median(nn[is.finite(nn) & nn > 0], na.rm = TRUE) / 2
  }
  if (!is.finite(tol) || tol <= 0) stop("Could not derive a positive spatial tolerance")
  sample_id <- factor(paste(unique(meta$SampleID), unique(meta$fov), sep = "_FOV"))
  sample_id <- factor(rep(as.character(sample_id[[1]]), nrow(meta)))
  region <- CellChat:::computeRegionDistance(
    coordinates = coordinates,
    meta = data.frame(group = idents, samples = sample_id, row.names = rownames(meta)),
    interaction.range = interaction_range, ratio = 1, tol = tol, k.min = k_min,
    contact.dependent = TRUE, contact.range = contact_range, contact.knn.k = NULL
  )
  dm <- region$d.spatial
  diag(dm) <- NA_real_
  d_min <- suppressWarnings(min(dm, na.rm = TRUE))
  if (!is.finite(d_min) || d_min <= 0) stop("Could not derive a valid inter-group spatial distance")
  list(coordinates = coordinates, ratio = 1, tol = tol, d_min = d_min, scale_distance = 1.5 / d_min,
       interaction_range = interaction_range, contact_range = contact_range, k_min = k_min)
}

ordered_labels <- function(x, celltype_order) {
  droplevels(factor(as.character(x), levels = intersect(celltype_order, unique(as.character(x)))))
}

load_cellchat_db <- function() {
  e <- environment()
  utils::data("CellChatDB.mouse", package = "CellChat", envir = e)
  get("CellChatDB.mouse", envir = e)
}

#' Spatially constrained CellChat for one representative FOV (all cells).
build_representative_cellchat <- function(input, niche_name, cfg) {
  meta <- input$meta
  labels <- ordered_labels(meta$celltype.l2, unlist(cfg$celltype_order))
  meta_cc <- data.frame(labels = labels, NicheID = meta$NicheID,
                        samples = factor(paste(meta$SampleID, paste0("FOV", meta$fov), sep = "_")),
                        BioRep_ID = meta$BioRep_ID, row.names = rownames(meta))
  sp <- choose_spatial_parameters(meta, labels, cfg$interaction_range_um, cfg$contact_range_um, cfg$k_min)
  cc <- createCellChat(object = input$expression, meta = meta_cc, group.by = "labels", datatype = "spatial",
                       coordinates = sp$coordinates, spatial.factors = data.frame(ratio = sp$ratio, tol = sp$tol))
  cc@DB <- subsetDB(load_cellchat_db())
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc, variable.both = FALSE)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = cfg$truncated_mean_trim, population.size = TRUE,
                          distance.use = TRUE, interaction.range = sp$interaction_range,
                          scale.distance = sp$scale_distance, k.min = sp$k_min, contact.dependent = TRUE,
                          contact.range = sp$contact_range, nboot = cfg$nboot, seed.use = cfg$seed)
  cc <- filterCommunication(cc, min.cells = cfg$min_cells)
  cc <- compute_pathways_robust(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc@options$revision <- c(sp[setdiff(names(sp), "coordinates")],
                           list(manuscript_niche = niche_name,
                                interpretation = "descriptive representative-FOV spatial prediction"))
  cc
}

#' Expression-based CellChat for one mouse-niche (focal pathways only;
#' population.size = FALSE so abundance does not drive the score).
build_mouse_support_cellchat <- function(input, niche_name, mouse_id, cfg) {
  meta <- input$meta
  labels <- ordered_labels(meta$celltype.l2, unlist(cfg$celltype_order))
  meta_cc <- data.frame(labels = labels, samples = factor(rep(mouse_id, nrow(meta))), BioRep_ID = mouse_id,
                        NicheID = niche_name, row.names = rownames(meta))
  cc <- createCellChat(object = input$expression, meta = meta_cc, group.by = "labels", datatype = "RNA")
  db <- subsetDB(load_cellchat_db())
  db$interaction <- db$interaction[db$interaction$pathway_name %in% unlist(cfg$support$pathways), , drop = FALSE]
  cc@DB <- db
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc, variable.both = FALSE)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = cfg$truncated_mean_trim, population.size = FALSE,
                          nboot = cfg$nboot, seed.use = cfg$seed)
  cc <- filterCommunication(cc, min.cells = cfg$min_cells)
  cc <- compute_pathways_robust(cc)
  cc <- aggregateNet(cc)
  if (length(cc@netP$pathways)) cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc@options$revision <- list(manuscript_niche = niche_name, BioRep_ID = mouse_id,
                              original_cell_count = input$original_cell_count,
                              analyzed_cell_count = input$analyzed_cell_count,
                              original_fov_count = input$original_fov_count,
                              interpretation = "mouse-level expression-supported prediction; cells are not independent replicates")
  cc
}

#' Sender-receiver edges of one pathway, ranked by probability.
pathway_edge_table <- function(cellchat, pathway, niche_name, analysis_type, biorep_id) {
  if (!pathway %in% cellchat@netP$pathways) return(data.frame())
  m <- cellchat@netP$prob[, , match(pathway, cellchat@netP$pathways), drop = TRUE]
  out <- expand.grid(source = rownames(m), target = colnames(m), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  out$prob <- as.vector(m)
  out$manuscript_niche <- niche_name
  out$pathway <- pathway
  out$analysis_type <- analysis_type
  out$BioRep_ID <- biorep_id
  out <- out[out$prob > 0, , drop = FALSE]
  out <- out[order(out$prob, decreasing = TRUE), , drop = FALSE]
  out$rank_within_pathway <- seq_len(nrow(out))
  total <- sum(out$prob)
  out$fraction_of_pathway <- if (total > 0) out$prob / total else NA_real_
  out
}

#' Aggregated interaction count/weight network with group sizes.
interaction_network_table <- function(cellchat, niche_name) {
  count <- cellchat@net$count
  weight <- cellchat@net$weight
  out <- expand.grid(source = rownames(weight), target = colnames(weight), stringsAsFactors = FALSE,
                     KEEP.OUT.ATTRS = FALSE)
  out$interaction_count <- as.vector(count)
  out$interaction_weight <- as.vector(weight)
  group_size <- table(cellchat@idents)
  total_strength <- rowSums(weight) + colSums(weight)
  out$source_cell_count <- as.numeric(group_size[out$source])
  out$target_cell_count <- as.numeric(group_size[out$target])
  out$source_total_communication_strength <- as.numeric(total_strength[out$source])
  out$target_total_communication_strength <- as.numeric(total_strength[out$target])
  out$manuscript_niche <- niche_name
  out
}

#' Outgoing/incoming signaling strength per pathway and cell type.
signaling_role_table <- function(cellchat, niche_name) {
  centr <- cellchat@netP$centr
  rows <- lapply(names(centr), function(pw) {
    z <- centr[[pw]]
    outn <- if (is.list(z)) z$outdeg else z[, "outdeg"]
    inn <- if (is.list(z)) z$indeg else z[, "indeg"]
    groups <- names(outn)
    if (is.null(groups)) groups <- levels(cellchat@idents)
    o <- as.numeric(outn); i <- as.numeric(inn)
    omax <- max(o, na.rm = TRUE); imax <- max(i, na.rm = TRUE)
    data.frame(manuscript_niche = niche_name, pathway = pw, celltype = groups,
               outgoing_strength = o, incoming_strength = i,
               outgoing_relative = if (is.finite(omax) && omax > 0) o / omax else NA_real_,
               incoming_relative = if (is.finite(imax) && imax > 0) i / imax else NA_real_,
               stringsAsFactors = FALSE)
  })
  if (!length(rows)) data.frame() else do.call(rbind, rows)
}

#' Per-mouse strength of each prespecified claim (focal sender -> receiver
#' share of the pathway's total predicted strength).
summarize_claims <- function(edge_table, claims) {
  if (!nrow(edge_table)) return(data.frame())
  mice <- unique(edge_table[, c("manuscript_niche", "BioRep_ID")])
  rows <- lapply(seq_len(nrow(mice)), function(k) {
    niche <- mice$manuscript_niche[[k]]; mid <- mice$BioRep_ID[[k]]
    cl <- Filter(function(z) z$niche == niche, claims)[[1]]
    d <- edge_table[edge_table$manuscript_niche == niche & edge_table$BioRep_ID == mid, , drop = FALSE]
    focal <- d$source %in% unlist(cl$sources) & d$target == cl$target & d$pathway == cl$pathway
    total <- sum(d$prob[d$pathway == cl$pathway])
    value <- sum(d$prob[focal])
    data.frame(manuscript_niche = niche, BioRep_ID = mid, claim = cl$label, focal_probability = value,
               pathway_probability = total, focal_fraction = if (total > 0) value / total else NA_real_,
               best_focal_edge_rank = if (any(focal)) min(d$rank_within_pathway[focal]) else NA_integer_,
               detected = value > 0, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Network centrality of the cell types in one signaling pathway: the four
#' measures of CellChat's "signaling role" heat map
#' (netAnalysis_signalingRole_network), computed as CellChat's
#' netAnalysis_computeCentrality computes them, from a saved edge table:
#' Sender = weighted out-degree, Receiver = weighted in-degree, Mediator =
#' flow betweenness (sna::flowbet), Influencer = information centrality
#' (sna::infocent, diag = TRUE, rescale = TRUE, cmode = "lower"). Each measure
#' is also given relative to its largest value, which is what the heat map shows.
#' @param edges  source, target, prob (edges with prob > 0)
#' @param nodes  all cell types of the network (the groups of the CellChat object)
pathway_centrality <- function(edges, nodes) {
  for (pkg in c("igraph", "sna")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Package ", pkg, " is needed for the network centrality")
  net <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
  if (anyNA(i <- match(edges$source, nodes)) || anyNA(j <- match(edges$target, nodes))) stop("Edge with a cell type that is not a node")
  net[cbind(i, j)] <- edges$prob
  G <- igraph::graph_from_adjacency_matrix(net, mode = "directed", weighted = TRUE)
  zero <- function(e) rep(0, nrow(net))
  m <- list(Sender = igraph::strength(G, mode = "out"), Receiver = igraph::strength(G, mode = "in"),
            Mediator = tryCatch(sna::flowbet(net), error = zero),
            Influencer = tryCatch(sna::infocent(net, diag = TRUE, rescale = TRUE, cmode = "lower"), error = zero))
  data.table::rbindlist(lapply(names(m), function(k) {
    v <- as.numeric(m[[k]]); top <- max(v, na.rm = TRUE)
    data.table::data.table(celltype = nodes, role = k, value = v, relative = if (is.finite(top) && top > 0) v / top else 0)
  }))
}

