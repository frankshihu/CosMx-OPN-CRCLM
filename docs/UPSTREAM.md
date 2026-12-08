# Upstream steps: from the AtoMx exports to the analysis objects

The analyses of this repository (`scripts/07`–`16`) start from finished analysis objects. The steps that built those objects are in `scripts/01`–`06c`. They are **provenance code**: they record, in runnable form, how the objects were made, and they were not re-run for this release. The objects to deposit are the ones the original steps produced (list at the end).

Why not re-run them: the cell-type annotation rests on subclusters that the authors relabelled by eye (step 05). A new run numbers the subclusters anew, so the relabelling would no longer apply to the same cells, and Harmony, UMAP and Leiden clustering do not give identical results across package versions. The label tables of the original run are therefore part of the deposit, and step 06 uses them by default.

## The chain

| Step | Script | Input | Output in `results/upstream/` | Existing object it corresponds to (under `legacy_root`) | Source |
|---|---|---|---|---|---|
| 01 | `scripts/01_reference.R` | liver atlas, MC38 scRNA-seq | `01_reference/reference_celltype_l2_liver.rds` | `Reference_datasets/…/merged.MC38_celltype_l2.liver_07_28_25.rds` | ported; see note 1 |
| 02 | `scripts/02_import_slide.R <slide>` | AtoMx Seurat export, reference | `02_import/<slide>_import.rds` | `Liver_<slide>/Seurat/06_rds_outputs/nano_obj_<slide>_harmony_integrated.Rds` | ported |
| 03 | `scripts/03_fastreseg.R <slide>` | step 02, AtoMx transcript file | `03_fastreseg/<slide>_fastreseg.rds` | `Liver_<slide>/FastReseg/seuratObject_FastReseg.Rds` | ported |
| 04 | `scripts/04_integrate.R` | both step-03 objects | `04_integrate/integrated.rds`, `tumor_compartment.rds`, `liver_compartment.rds` | `Integrated/06_rds_outputs/post_fastreseg_revised.rds`, `colon_cancer_revised.rds`, `normal_liver_revised.rds` | **reconstructed** |
| 05 | `scripts/05_annotate.R tumor\|liver` | a compartment of step 04 | `05_annotate/<compartment>_labels.rds`, `_subclusters.csv` | `Integrated/06_rds_outputs/colon_cancer_celltype.l2_revised.rds`, `normal_liver_celltype.l2_revised.rds`; `Integrated/03_cluster_annotation/*/…_meta_data.csv` | ported |
| 06 | `scripts/06_finalize.R` | step 04 + the label tables | `06_finalize/integrated_final.rds`, `tumor_object.rds`, `cancer_cells.rds`, `analysis_object.rds` | `post_fastreseg_integrated_final_revised.rds`, `Tumor_integrated_filtered_09_16_25.rds`, `Tumor_filtered_09_16_25.rds`, `Full_dataset_for_figure_plotting.rds` | ported; analysis object **reconstructed** |
| 06c | `scripts/06c_myeloid_object.R` | analysis object | `06c_myeloid/myeloid_subset.rds`, `myeloid_object.rds` | `Myeloid_subset.rds`, `Myeloid_cleaned.rds` | ported; subset **reconstructed** |

All settings, including the relabelled subclusters and the rules of the tumor object, are in `config/upstream.yml`, each traced to the original script. A step writes only under `results/upstream/<step>/` and stops rather than replace an existing file.

What each step does is described in the first lines of its script. In short: 02 cleans the AtoMx export, assigns tissue pieces from the FOV ranges, normalizes (SCTransform), integrates the pieces (Harmony) and transfers labels from the reference; 03 re-segments with FastReseg and adds the new counts as assay `Updated_RNA`; 04 merges the slides, integrates them and splits the cells into tumor and normal-liver compartments by AtoMx niche; 05 clusters each compartment, subclusters every cluster and applies the authors' relabelling; 06 joins the labels, names the niches T1–T8 and L1–L2, removes cells that failed AtoMx QC and derives the tumor object and the analysis object; 06c builds the myeloid object of Fig. 5.

## Running

Each script has a `--check` mode that lists its inputs and the packages it needs, and writes `results/upstream/<step>/input_check.csv`:

```sh
Rscript scripts/02_import_slide.R KOKOM1 --check
Rscript scripts/06_finalize.R --from-legacy --check
```

`--from-legacy` starts a step from the existing object that the previous step made (paths in `config/upstream.yml`, `legacy_objects:`), so a step can be run on its own. `06_finalize.R --recompute-labels` uses the label tables of step 05 instead of the deposited ones.

Packages beyond those of the analysis steps: `harmony` (steps 02–06c), `FastReseg` (step 03; Nanostring, GitHub), `fs` (step 03) and `scop` (step 06c, optional: it adds the Slingshot fit of the submitted Fig. 5). A full run takes many hours and well over 100 GB of memory for steps 04–06.

## Checking the existing objects

`tools/verify_upstream_lineage.R` reads the existing objects one at a time and checks that they relate to each other as the steps say, without recomputing anything:

```sh
Rscript tools/verify_upstream_lineage.R
```

It writes `results/upstream/verify/lineage_checks.csv` (one row per check: PASS, FAIL or NOTE). It checks, among others, that the FastReseg cells are imported cells; that the integrated object holds the cells of both FastReseg objects with at least 50 resegmented counts, and the assays RNA and Updated_RNA; that the compartments are the integrated cells of their niches; that the label tables follow from the subcluster tables and the relabelling in `config/upstream.yml`; that the final object is the integrated object without the cells that failed QC, with the labels, niche names and clusters the rules give; that the tumor object and the cancer-cell object follow their rules; that the analysis object is the final object with `celltype.l3` added and the listed columns removed; and which object the myeloid subset was taken from. The first run reads about 13 large objects (one to two hours); the metadata are cached, so later runs take seconds.

## Reconstructed steps

No saved script writes these objects; they were made in interactive sessions. The code rebuilds them from the scripts that read them and from the objects themselves, and the verification above tests each claim. On the authors' objects (5 Dec 2026) all 58 checks passed; the three notes are information (the cell types of the reference, the assays of the analysis object, and that the myeloid subset was not taken from the tumor object).

- **Integrated object and compartments (step 04;** `post_fastreseg_revised.rds`, `colon_cancer_revised.rds`, `normal_liver_revised.rds`, 4–7 Sep 2025). The integration script keeps only `Updated_RNA` (`DietSeurat`), but the annotation scripts and the final objects use the `RNA` assay too, so both are kept. Unlike the script, the objects name the cells `slide1_` (KOKOM1) and `slide2_` (WTKOM1), KOKOM1 merged first, and they hold only cells with at least 50 resegmented counts: the 55,121 cells missing from them (12,477 KOKOM1, 42,644 WTKOM1) all have 5–49 counts, and every cell kept has 50 or more. The metadata columns removed are exactly those of the script. The resolutions (0.4–1.0) are those step 06 reads. The compartments are split by AtoMx niche as in the script.
- **Liver label table (step 05;** `normal_liver_celltype.l2_revised.rds`). Two renames are in the saved table but not in the liver script: "Kuffer Cells" (sic, written by the script for two subclusters; 817 cells) became "Kupffer Cells", and "CD8T" (1,166 cells) became "T Cells", as the tumor script does. Every other label follows from the subcluster tables and the relabelling in the script.
- **Analysis object (step 06;** `Full_dataset_for_figure_plotting.rds`, Jan 2026). The figure script reads it, adds `celltype.l3` (the five cancer-cell types joined) and saves it again. Compared with the final integrated object it has the same cells and the same values, `celltype.l3`, and 41 metadata columns fewer (AtoMx QC flags and fields, earlier clusterings, FastReseg fields; listed in `config/upstream.yml`).
- **Myeloid subset (step 06c;** `Myeloid_subset.rds`, Feb 2026). The monocytes and M1-like and M2-like macrophages of the analysis object (147,512 cells; the verification confirms the cell set).

## Kept as in the original, and known differences

1. **Reference.** The label transfer (step 02) read `merged.MC38_celltype_l2.liver.rds` of 20 May 2025. No saved script records how that file was made; `scripts/01_reference.R` is the later rebuild of 28 Jul 2025, whose MC38 labels are renamed (TIL.CD4, TIL.CD8, …) where the 20 May file has CD4T, CD8T and H19+ CC. The original scripts named the file by a path on another network share; the authors confirmed that the reference is the file of that name in `Reference_datasets/GSE164908_RAW/MC38/Results/`. Step 02 reads it, and it is the one to deposit. The rebuild also drew the atlas cells without a seed; `01_reference.R` sets one.
2. **Metadata columns removed by position.** The original scripts removed and renamed AtoMx metadata columns by position (`config/upstream.yml`). The steps do the same and write the names of the columns removed to `metadata_columns.csv`, so a different export layout shows up.
3. **Levels of `celltype.l2`.** Step 06 makes `celltype.l2` a factor with fixed levels. With the renames above, every label of both tables is one of them, and every cell of the objects has a cell type; step 06 stops if a label falls outside the levels.
4. **FastReseg on KOKOM1.** The standard call failed on this slide; the cutoffs came from `runPreprocess()` and transcripts of SVM class 0 were removed before the full pipeline. FastReseg names its flagged files by row of the file table; the original paired them with FOV ids, which is the same when the FOV ids run 1..n. The step pairs by row and records whether the two agree (`fastreseg_files.csv`).
5. **Cells after FastReseg.** Cells that FastReseg split or newly formed are dropped: only cells present before and after re-segmentation are kept.
6. **Myeloid integration.** Harmony in step 06c integrates over `SampleID`, which is the condition (docs/ANALYSIS_NOTES.md, note 6).
7. **Corrected.** The typo `Colon_CancerizeData` (for `NormalizeData`) of the tumor annotation script. The column name `Sub_Cluter` (sic) is kept because the analysis objects use it.
8. **Left out.** Marker tables, plots, test runs and the exploratory analyses in the original scripts, and their annotations at resolution 1.4 from a key file, which were overwritten later in the same scripts. None of these change the objects.

## Data to deposit with the analysis objects

- `Reference_datasets/GSE164908_RAW/MC38/Results/merged.MC38_celltype_l2.liver.rds` (label-transfer reference, 20 May 2025)
- `Integrated/06_rds_outputs/colon_cancer_celltype.l2_revised.rds` and `normal_liver_celltype.l2_revised.rds` (label tables)
- `Integrated/03_cluster_annotation/*_Cluster_*/*_meta_data.csv` (subcluster tables behind the label tables)
- the analysis objects read by `scripts/07`–`16` (`config/paths.example.yml`)
