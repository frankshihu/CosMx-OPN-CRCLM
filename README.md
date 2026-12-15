# CosMx-OPN-CRCLM

Analysis code for the CosMx spatial transcriptomics data in:

> Czabala, Zhao *et al.* Distinct and cooperative roles of host and tumor OPN/SPP1 in colorectal cancer liver metastasis. *Nature Communications* (under revision).

The code starts from the annotated analysis objects and writes the tables and figure panels of the CosMx data in the manuscript. The steps that built those objects from the AtoMx exports are included as provenance code (`scripts/01`–`06c`, `docs/UPSTREAM.md`). Raw and AtoMx-processed data are in GEO ([GSE309155](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309155)).

## Study design

MC38-met tumor cells (Spp1 wild type or knock-out) were injected into wild-type or Spp1-knock-out mice, and liver metastases were profiled on two CosMx slides (mouse Universal Cell Characterization panel).

| Condition | Tumor Spp1 | Host Spp1 | Slide | Fields of view |
|---|---|---|---|---:|
| WTt-WTm | WT | WT | WTKOM1 | 156 |
| WTt-KOm | WT | KO | WTKOM1 | 175 |
| KOt-WTm | KO | WT | KOKOM1 | 123 |
| KOt-KOm | KO | KO | KOKOM1 | 90 |

**Unit of analysis.** The tissue pieces on the slides could not be assigned to individual mice with certainty, so each condition is treated as one sample and all its cells are analysed together. P values and z-scores describe the arrangement of cells in this tissue, not reproducibility across animals. Each condition lies on one slide region, so slide and condition cannot be separated. `docs/ANALYSIS_NOTES.md` explains this and the other analysis decisions the code refers to.

## What is here

| Figure | Panels drawn by this code | Analysis |
|---|---|---|
| 2 | C–E | `scripts/07_descriptive.R` |
| 3 | A–E; F (images) | `scripts/07_descriptive.R`, `scripts/14_fov_images.R` |
| 4 | A–F, O; G–J (images) | `scripts/07_descriptive.R`, `scripts/10_cellchat.R`, `scripts/14_fov_images.R` |
| 5 | A–G | `scripts/07_descriptive.R`, `scripts/13_myeloid_trajectory.R` |
| 6 | A, B, D, E, J, O; C, M (images) | `scripts/07_descriptive.R`, `scripts/11_colocalization.R`, `scripts/14_fov_images.R` |
| 7 | A–G, K; H–J (images) | `scripts/07_descriptive.R`, `scripts/10_cellchat.R`, `scripts/11_colocalization.R`, `scripts/12_insitucor.R`, `scripts/14_fov_images.R` |
| S1 | B, C | `scripts/07_descriptive.R` |
| S2 | A, B; C (images) | `scripts/07_descriptive.R`, `scripts/14_fov_images.R` |
| S3 | A, B | `scripts/10_cellchat.R` |
| S4 | whole figure | `scripts/10_cellchat.R` |
| S5 | whole figure | `scripts/10_cellchat.R` |
| S6 | A–D | `scripts/16_stellate_cells.R` |
| S7 | A | `scripts/07_descriptive.R` |
| S10 | whole figure | `scripts/12_insitucor.R` |

Figure and panel numbers follow the final manuscript and supplement (December 2026). Each figure script is named after the figure it draws (`figures/figS3_S5.R` draws Supplementary Figs. 3–5). `bash run_r1_panels.sh collect` copies every panel into `results/figures/R1_panels/` under its manuscript name.

**Fig. 4O (MAPK signature score).** The score of each cancer cell is computed with `Seurat::AddModuleScore` from nine genes of the MAPK Pathway Activity Score (MPAS; Wagle *et al.*, *npj Precis. Oncol.* 2, 7, 2018: *Spry2*, *Spry4*, *Etv4*, *Etv5*, *Dusp4*, *Dusp6*, *Ccnd1*, *Epha2*, *Epha4*; the tenth gene, *Phlda1*, is not in the CosMx panel), in the cancer-cell object, as in the original analysis (`scripts/07_descriptive.R signature`). The groups are compared with WTt-WTm by two-sided Wilcoxon tests on cells.

`docs/figure_panel_inventory.csv` lists every panel with its analysis step, figure script, output file and run script, and says which panels have been checked on the real data and what the authors still have to confirm. The other panels of the manuscript (human data, wet-lab experiments, AtoMx image exports, schematics) are not made by this code.

**How the analysis objects were made.** `scripts/01`–`06c` hold the steps that built the analysis objects from the AtoMx exports: label-transfer reference, import and quality annotations of each slide, FastReseg re-segmentation, integration of the two slides, cell-type annotation of the tumor and liver compartments, niche names, and the tumor, analysis and myeloid objects. They are provenance code: they record how the objects were made and were not re-run for this release, because the cell-type annotation rests on subclusters that the authors relabelled by hand. Five objects were made in interactive sessions; the steps that rebuild them are reconstructed and marked as such. `tools/verify_upstream_lineage.R` checks the existing objects against these steps. `docs/UPSTREAM.md` describes the chain, the reconstructed steps and the data to deposit with the objects.

**Not included.** Fig. 5H of an earlier version of the figure (state markers along a separate scVI diffusion pseudotime) is not drawn by this code. The analyses of human data (TCGA, scRNA-seq) are by other authors and are not here.

**Fields of the image panels.** The scripts used for the submission record the field of view of only a few published images. `config/fov_images.csv` names a documented candidate for each image panel; rows marked `TO CONFIRM` have not been compared with the published panel.

## Layout

```
config/    params.yml (all settings), paths.example.yml, sample and field tables,
           fov_images.csv (the image panels and their fields), upstream.yml (settings
           of the upstream steps)
R/         functions only (no side effects when sourced)
scripts/   01-06c: upstream steps that built the objects (provenance, docs/UPSTREAM.md);
           00, 07-16: analysis steps; each reads the objects or earlier tables and writes tables
figures/   one script per figure; panels are drawn from tables, no statistics
tests/     testthat/ unit tests; equivalence/ checks of results (reference/ holds summary
           tables of the authors' run, no per-cell rows, used as reference values);
           synthetic/ makes random test data
tools/     run_common.sh (shared by the run scripts), environment and integrity checks,
           verify_upstream_lineage.R (checks the objects against the upstream steps)
docs/      ANALYSIS_NOTES.md, UPSTREAM.md, figure_panel_inventory.csv
run_*.sh   one command per analysis: runs the steps, draws the panels, checks the result
```

## Requirements

R 4.4 or later (developed with R 4.4.3, Seurat 5.4, SeuratObject 5.3). `Rscript tools/check_environment.R` lists the packages the pipeline uses and which of them are missing. The object of all cells is a 16 GB file that takes about 37 GB in memory, and the cancer-cell object of Fig. 4O is a 9 GB file, so the steps that read them need a machine with plenty of memory; drawing figures from tables needs little.

## Set-up

```sh
cp config/paths.example.yml config/paths.yml
```

Then set `legacy_root` in `config/paths.yml` to the folder that holds the analysis objects and the colour scheme (`inputs$color_scheme`, an R data file with the palettes of the figures; every figure script reads it, also when it draws from tables). `config/paths.yml` is the only file with paths of your machine and is not tracked by git. Results are written to `results/` (also not tracked).

## Running

Unit tests (no data needed):

```sh
Rscript tests/testthat.R
```

To try the object-reading steps without the real data, make a small random data set, point `legacy_root` at it, and run the steps on it:

```sh
Rscript tests/synthetic/make_synthetic_objects.R /tmp/cosmx_synthetic
Rscript scripts/07_descriptive.R markers
bash run_expression_and_images.sh
```

(The centrality step and Fig. 4E are left out in this trial, because they need the CellChat tables of the real data.)

With the real objects, the analyses run in this order. Each `run_*.sh` script names its steps in its header, can run single steps (`bash run_x.sh step1 step2`) and writes a log and a status table to `results/logs/`. The scripts that run an analysis end with a table of checks.

```sh
Rscript scripts/00_setup_metadata.R --check
Rscript scripts/07_descriptive.R
Rscript scripts/10_cellchat.R
Rscript scripts/13_myeloid_trajectory.R
Rscript scripts/16_stellate_cells.R extract
bash run_fig5_efg.sh
bash run_pooled_colocalization.sh
bash run_fig7k_insitucor.sh
bash run_figS6_stellate.sh
bash run_expression_and_images.sh
bash run_r1_panels.sh
```

| Command | What it does |
|---|---|
| `scripts/00_setup_metadata.R --check` | checks the sample and field tables in `config/` |
| `scripts/07_descriptive.R` | cell-type and niche proportions, source of the Spp1 transcripts, marker genes, per-cell table for UMAPs and maps, expression tables, MAPK signature score of the cancer cells |
| `scripts/10_cellchat.R` | CellChat on one representative field per niche |
| `scripts/13_myeloid_trajectory.R` | Slingshot pseudotime of the myeloid cells |
| `scripts/16_stellate_cells.R extract` | per-cell table of the mesenchymal marker genes |
| `run_fig5_efg.sh` | Fig. 5E–G on one monocyte-to-macrophage axis |
| `run_pooled_colocalization.sh` | co-localization of cell types within each niche (Fig. 6D, 7G) |
| `run_fig7k_insitucor.sh` | InSituCor with neighbours on the same slide (Fig. 7K, S10) |
| `run_figS6_stellate.sh` | stellate cells and fibroblasts (Supplementary Fig. 6) |
| `run_expression_and_images.sh` | tables for the dot plots, bars and violins; MAPK signature score (Fig. 4O); pathway centrality; images of single fields of view |
| `run_r1_panels.sh` | draws every panel from the tables and collects them in `results/figures/R1_panels/` under the manuscript's panel names (PDF, SVG, PNG, TIFF) |

## Mouse-level analyses

The repository also holds versions of several analyses in which every tissue piece is taken as one animal (pseudobulk gene tests, co-localization, niche prevalence, InSituCor replication, CellChat recurrence). They are **not used in the manuscript**, because the pieces could not be assigned to animals with certainty, and are kept for studies in which the animals are identified. Where they are:

- `scripts/08_niche_reproducibility.R`, `scripts/09_pseudobulk_genes.R` and the `figures/figS_*` scripts (each says so in its first lines);
- modes of other stage scripts, named in their headers: `scripts/11_colocalization.R` (`condition`, `niche`, `radius`), `scripts/12_insitucor.R` (`prepare`, `analyze`, `summarize`), `scripts/13_myeloid_trajectory.R` (`mouse`), `scripts/16_stellate_cells.R` (`analyze`). Some of these are the default of the script; the manuscript uses the modes `pooled`, `allcells` and `one_axis`, which the `run_*.sh` scripts call;
- panels with `mouse` in their name (for example `figures/fig6.R D_mouse`);
- mouse-level tables that stages 07, 10 and 13 write next to the all-cells tables (for example the folder `per_mouse/` and tables with `by_mouse`, `mouse_` or `recurrence` in their name). The manuscript panels do not read them.

`run_design.sh` runs the mouse-level analyses and figures for a given assignment of pieces to animals (`config/samples.csv`, `config/fov_map.csv`).

## Data availability

- Raw and AtoMx-processed data: GEO GSE309155.
- Analysis objects read by this pipeline, the label-transfer reference and the cell-type label tables (`docs/UPSTREAM.md`): to be deposited (DOI to be added).

## Authorship of the code and use of AI tools

The original analysis code (in the authors' analysis scripts, from which every step here was ported) was written by the authors. Claude (Anthropic), an AI assistant, was used under the authors' direction to turn that code into this pipeline: to simplify and reorganize it into stage, figure and run scripts, to correct errors found along the way, to write tests and checks, to audit the code and its outputs against the manuscript figures, and to prepare the documentation and the repository. The authors reviewed the changes, ran the pipeline on the real data and take responsibility for the code and the results.

## Licence and citation

MIT licence (`LICENSE`). Please cite the article above; `CITATION.cff` holds the reference.
