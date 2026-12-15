# Analysis notes

Decisions and corrections that the code refers to. Each note says what was done, why, and where it lives in the code. The settings named here are in `config/params.yml`.

## 1. Unit of analysis

The tissue pieces on the two slides could not be assigned to individual mice with certainty: no record of which piece came from which mouse was kept. The manuscript therefore treats each of the four conditions as one sample and analyses all its cells together. P values and z-scores of these analyses describe the arrangement of cells in this tissue. They do not measure reproducibility across animals. Each condition lies on one slide region, so slide and condition cannot be separated.

The repository also holds mouse-level versions of several analyses, in which every tissue piece is taken as one animal (`mouse_id = Sample_ID__Tissue_ID`; 17 pieces in `config/samples.csv` and `config/fov_map.csv`, or 15 with the design `mapping_20261201`, which joins two small pieces to their neighbours). They are not used in the manuscript. They are kept, under separate mode and panel names (`*_mouse`), for studies in which the animals are identified. `run_design.sh` runs them.

## 2. Spp1 transcripts in knock-out cells

The knock-out disrupts an exon and removes the protein, but part of the mRNA remains and is detected by the CosMx probes in knock-out cells. Spp1 counts therefore cannot be used to tell knock-out from wild-type cells, and no step of the pipeline uses them to confirm or question a genotype label.

One exploratory mouse-level analysis that is not used in the manuscript (`scripts/16_stellate_cells.R analyze`, sections 6a–6d; `figures/figS_stellate.R`, panels e–g) treats the Spp1 signal of host cells in host-knock-out mice as background. Given the above, that assumption is not safe, and the code says so.

For the UMAPs of Spp1 expression (panel 4D of an earlier version of the figure, no longer in the manuscript) the authors set Spp1 to 0 in tumor cells of tumor-knock-out samples and in all non-tumor cells of host-knock-out samples (`figures$descriptive$fig4D$genotype_mask`). `figures/fig4.R SPP1_UMAP` also writes the unmasked version and the number of cells set to 0 per sample.

## 3. Cells counted in the "tumor nodule" tables

The original script excluded liver cells from the tumor-nodule tables with a filter that misspelled "Kupffer Cells", and it dropped cell types that were missing from a list of factor levels from some tables but not from others. The three tables behind Fig. 2E, 3D–E, 4H, 6A and 7A therefore counted slightly different cells.

The pipeline writes both versions (`scripts/07_descriptive.R proportions`). `corrected`, used by the figures, counts one cell set in all tables: every cell of niches T1–T8 except hepatocytes, cholangiocytes, Kupffer cells and erythrocytes. `legacy` reproduces the submitted tables exactly, for comparison (`descriptive$tumor_nodules`; `tests/equivalence/test-stage07-legacy.R`). The differences are small and are written to `comparison_legacy_vs_corrected.csv`.

Fig. 3: the panels follow the figure (D = niches by sample, E = cell types by niche).

## 4. Reading the analysis object

The analysis object is a 37 GB R object in a gzip-compressed file. A damaged read of such a file gives only a warning in R ("invalid or incomplete compressed data") and a truncated object. `read_frozen_rds()` (`R/io.R`) turns any such warning into an error, so a stage stops instead of continuing with damaged data. `tools/verify_analysis_object.R` compares the object with two other objects that hold the same cells.

## 5. Co-localization of cell types (Fig. 6D, 7G)

`scripts/11_colocalization.R pooled`, for each tumor niche, all cells of the niche together:

1. Two cells are neighbours if they lie within 40 µm of each other in the same field of view.
2. For an index cell type A, the number of A–B neighbour pairs is counted over all fields.
3. Null: the A cells stay in place and the labels of all other cells are shuffled within their field, 999 times (the test of the submitted analysis).
4. z = (observed − mean of the shuffles) / SD of the shuffles. Each pair is tested with A and with B as the index; the panel shows the mean of the two z.

Pairs of a cell type with itself are not tested and are drawn as grey boxes. The table also holds log2(observed / expected) under a second null (all labels shuffled), an effect size that does not grow with the number of cells. `tests/equivalence/test-stage11-pooled.R` checks the result against an independent calculation and a stored reference run.

## 6. Pseudotime of the myeloid cells (Fig. 5)

The submitted Slingshot fit ran on the two-dimensional UMAP with the three cell-type labels as its only nodes, and showed one lineage. For the revision, panels D–G use a Slingshot fit on the first 10 Harmony components with monocytes as the start and M1-like and M2-like macrophages as the two ends (`scripts/13_myeloid_trajectory.R revised`). Each cell gets one value on a monocyte-to-macrophage axis: the mean of its pseudotimes on the two branches, weighted by its assignment to them (`one_axis`). Panel H (scVI) is not drawn by this pipeline.

## 7. InSituCor (Fig. 7K, Supplementary Fig. 10)

In the submitted run the cells of both slides lay in one coordinate plane, so cells of different slides could be taken as neighbours, and the module search was conditioned on the experimental group only. `scripts/12_insitucor.R allcells` repeats the analysis with the 100 nearest neighbours of a cell taken from its own slide, in three versions: `frozen` (the submitted modules, re-scored), `group` (modules rediscovered, conditioned as submitted) and `celltype` (rediscovered, conditioned on cell type, group, total counts and background, as the method recommends). The figures use the version named in `insitucor$allcells$manuscript_version` (`celltype`). The interferon-response module is found in all versions with nearly the same genes; other modules of the submitted run are not found again once cell type is conditioned on. `figures/fig7.R K_compare` draws the versions side by side; `figures/fig7.R K_submitted` and `figures/figS10.R submitted` still draw the submitted run.

The colour bar of Fig. 7K is the correlation (r) between a cell type's expression of a gene and the module score of the cell's surroundings.

## 8. CellChat (Fig. 4B-E, 7E, Supplementary Figs. 3-5)

`scripts/10_cellchat.R` runs CellChat with its spatial constraints on one representative field of view per tumor niche (`cellchat`) and saves the networks as tables. Communication probabilities are weighted by the distance between cells (`distance.use = TRUE`; interaction range 250 µm, contact range 10 µm, tolerance = median cell radius of the field, distances scaled so that the smallest distance between cell groups is 1.5; `cellchat` in `config/params.yml`, `choose_spatial_parameters()` in `R/cellchat_helpers.R`). The submitted analysis ran CellChat on the same fields and cells without the distance weighting; the revision corrects this, and the networks of the two runs share nearly all sender-receiver pairs (Spearman 0.87-0.98 between their strengths, by niche).

The panels are drawn from those tables with ggplot2 (`R/plot_cellchat.R`), so drawing them does not need the CellChat objects. As in CellChat's own circle plots, every predicted interaction is drawn, the weakest with a thin line, line width grows with strength, and signaling within a cell type is drawn as an oval loop. The signaling heatmaps (Fig. 4C, Supplementary Fig. 4) follow CellChat's layout: each pathway relative to its largest value, totals per cell type on top, a colour strip of the cell types at the bottom, and pathway totals at the right on CellChat's compressed scale, -1/log(total), on which weak pathways remain visible next to a dominant one. Fig. 4C shows the 20 pathways with the largest outgoing strength (99.98% of the total in the T1 field) so that their names are legible; `figures/fig4.R C_ALL` draws all of them; names of cell types sit on a white box so that a loop passing behind them does not hide them. The plots show the same quantities as CellChat's but are not pixel-identical to them.

Fig. 4E (`centrality`): sender and receiver scores are the summed outgoing and incoming communication probabilities of a cell type, as in CellChat; mediator and influencer are flow betweenness and information centrality, computed with the functions CellChat calls (`sna::flowbet`, `sna::infocent`).

## 9. Hepatic stellate cells and fibroblasts (Supplementary Fig. 6)

`scripts/16_stellate_cells.R` separates the mesenchymal cells into quiescent and activated stellate cells (liver) and Acta2-high and Acta2-low fibroblasts (tumor) by the Acta2 expression of their sub-clusters, and reports their Spp1 transcripts next to those of tumor cells and macrophages, all cells of a group together (`pooled`).

## 10. Dot plots, bars and violins (Fig. 6E, 6J, 6O, 7C, 7D, 7F, Supplementary Figs. 1B–C, 7A)

`scripts/07_descriptive.R expression` writes one table per panel with the statistics of a Seurat dot plot: average expression (mean of the normalized values on the linear scale), percent of cells with a transcript, and the average scaled across the groups of the plot. The unit tests compare these with `Seurat::DotPlot`, and `tests/equivalence/test-expression-images.R` compares them with Seurat's marker tables.

The original scripts hold no code for panels 6E, 6J, 6O, 7D and 7F. Their gene lists were read from the figures (`descriptive$expression$sets`). Fig. 6J shows the mean of the log-normalized expression in the cancer cells of each sample.

## 10a. MAPK signature score (Fig. 4O)

`scripts/07_descriptive.R signature` computes the score as the original figure script did: in the object of the cancer cells of the main tumor clusters (`Tumor_filtered_09_16_25.rds`), the Updated_RNA counts are log-normalized and `Seurat::AddModuleScore` scores nine genes of the MAPK Pathway Activity Score (Wagle *et al.*, 2018; *Spry2*, *Spry4*, *Etv4*, *Etv5*, *Dusp4*, *Dusp6*, *Ccnd1*, *Epha2*, *Epha4*; *Phlda1* is not in the CosMx panel) against five control genes per gene drawn from genes of similar mean expression (24 bins, seed 1). AddModuleScore draws its control genes from the genes of the object it is given, binned by their mean over its cells, so the score depends on the cells of that object; it is therefore computed in the same object as before, not in the analysis object. Each group is compared with WTt-WTm by a two-sided Wilcoxon rank-sum test on cells (as ggpubr's `stat_compare_means` did for the published panel); with hundreds of thousands of cells even a small shift gives a very small P, so the medians and quartiles are written next to the P values (`results/07_descriptive/signature/fig4O_tests.csv`).

## 11. Images of single fields of view (Fig. 3F, 4G–J, 6C, 6M, 7H–J, Supplementary Fig. 2C)

`scripts/14_fov_images.R` draws the cells of a field with their outlines and the positions of chosen transcripts. The panels and their fields are listed in `config/fov_images.csv`. The original scripts record the field of only a few published images; rows marked `TO CONFIRM` use the best documented candidate (a field of the niche used in the CellChat analysis, or a field from the example lists of the original script). `scripts/14_fov_images.R select` lists the fields with the largest share of each niche.

## 12. Names of the original scripts

Script headers say "Ported from Rscripts/…". These are the analysis scripts used for the submission. They are archived by the authors and are not part of this repository.

## 13. How the analysis objects were made

`scripts/01`–`06c` record the steps from the AtoMx exports to the analysis objects (import, FastReseg re-segmentation, integration, cell-type annotation, niche names, tumor, analysis and myeloid objects). They were not re-run for this release: the annotation rests on subclusters that the authors relabelled by hand, which a new run would number differently, so the label tables of the original run are deposited and used. Five objects were made in interactive sessions; the steps that rebuild them are reconstructed, marked in the scripts and checked against the existing objects by `tools/verify_upstream_lineage.R`. `docs/UPSTREAM.md` gives the details.
