# Analysis code: "Body mass index, but not epicardial fat coverage, is associated with the molecular state of human epicardial adipose tissue"

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25201734.svg)](https://doi.org/10.5281/zenodo.25201734)

This package holds the scripts behind every result, figure and table of the manuscript and its Supplementary Materials (submitted to *Obesity*). It starts from the gene-count tables, the metabolomics core's workbooks, the XCMS feature tables, the coverage masks and the public replication data, and ends with the figures, Table 1 and Table S1.

Licence: MIT (see `LICENSE`).

## Preprint

Aras KK, Richards K, Gupta S, Mircea AA, Rahnavard A, Crandall KA, Efimov I. Body mass index, but not epicardial fat coverage, is associated with the molecular state of human epicardial adipose tissue. *bioRxiv* 2026. doi:10.64898/2026.12.08.772409 ([bioRxiv](https://www.biorxiv.org/content/10.64898/2026.12.08.772409v1))

Data: RNA-seq, GEO [GSE334029](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334029); metabolomics and lipidomics, Metabolomics Workbench [ST005210](https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST005210).

## Software

| Software | Version |
|---|---|
| R | 4.4.1 (Bioconductor 3.20) |
| DESeq2 | 1.46.0 |
| limma | 3.62.2 |
| edgeR | 4.4.2 |
| fgsea | 1.32.4 |
| msigdbr | 26.1.0 (MSigDB Hallmark 2026.1.Hs) |
| org.Hs.eg.db | 3.20.0 |
| AnnotationDbi | 1.68.0 |
| ashr | 2.2.63 |
| SeuratObject | 5.3.0 (only to read the single-nucleus reference) |
| Python | 3.9.6 |
| numpy, pandas, scipy, statsmodels, scikit-learn | 2.0.2, 2.3.3, 1.13.1, 0.14.6, 1.6.1 |
| matplotlib, pillow, openpyxl, h5py, lxml, pypdf, python-docx | 3.9.4, 11.3.0, 3.1.5, 3.14.0, 6.1.1, 6.13.3, 1.2.0 |
| pdftoppm (poppler) | 26.10.0 (Figure 1A only) |
| ProteoWizard msconvert | 4.0 (used beforehand to convert the MSE runs to mzML; not called by the scripts) |

`requirements.txt` (Python) and `requirements_R.txt` (R) list the same versions. The figures use the Arial font. The scripts were run on macOS. The permutation scripts use `parallel::mclapply`, which needs forked processes (macOS or Linux).

## Configuration

Every script reads its locations from one place: `scripts/config.py` for Python and `scripts/config.R` for R. They follow the same rules:

- `DATA_DIR` holds the inputs (layout below). The default is `data/` inside the package.
- `OUT_DIR` receives everything the scripts write: tables, logs and figures. The default is `out/` inside the package. Figures go to `OUT_DIR/figures/`.

To change either one, set an environment variable of the same name, or fill in `config.txt` at the package root. An environment variable takes precedence over `config.txt`. A relative path is read relative to the package root.

```
DATA_DIR=/path/to/data OUT_DIR=/path/to/results bash run_all.sh
```

## Inputs

### Public

| Input | Source | Used by |
|---|---|---|
| Count matrix (80 libraries) and sample records of this study | GEO GSE334029 | 10 (check of the deposited matrix), 03 (sample characteristics, RIN) |
| Raw reads of this study | GEO GSE334029 / SRA | not read by the scripts. The STAR outputs below were produced from them |
| Targeted and untargeted metabolomics and lipidomics of this study | Metabolomics Workbench ST005210 (DOI 10.21228/M80G47) | the deposited tables equal the core's values used here |
| Replication cohort, epicardial and thymic fat | GEO GSE263644 (counts table and SOFT sample records) | 03, 80, 82 |
| Replication cohort, epicardial fat, lean vs obese | GEO GSE179455 (raw counts) | 81, 82 |
| Replication cohort, epicardial, mediastinal and subcutaneous fat | GEO GSE125856 (three count tables) | 81, 82 |
| Single-nucleus epicardial-fat reference (Puluca et al. 2026) | Zenodo 10.5281/zenodo.22911326 (`EAT_seurat_object.rds`) | 79 |
| HMDB 5.0, "All Metabolites" structures | hmdb.ca (`structures.sdf` or `structures.zip`) | 63 |
| LIPID MAPS Structure Database | lipidmaps.org (`LMSD.sdf.zip`; downloaded 27 October 2026) | 63 |
| MSigDB Hallmark gene sets | through the R package msigdbr 26.1.0 (no file needed) | all gene-program scripts |

### Available from the authors on request

| Input | Used by |
|---|---|
| Donor workbook (one row per donor: age, sex, race, BMI, comorbidities, cause of death, LVEF, recorded heart disease, RIN, recorded coverage). The de-identified part is published as Supplementary Data (Table S1). | 00, 00c, 02, 05, 70 |
| Heart photographs and the MATLAB coverage masks drawn on them (one folder per donor) | 05, 90, 95 (Figure 1B), 95b (Figure S2) |
| STAR outputs per library: `ReadsPerGene.out.tab` and `Log.final.out` (STAR 2.7.8a, Ensembl GRCh38 release 104) | 00, 10, 11 |
| Gene counts of the same 80 libraries against T2T-CHM13 (featureCounts) | 23 |
| Core workbooks of the targeted metabolomics and lipidomics (sheets 'Raw data' and 'Data with IDs', with injection order, pooled QC and NIST) | 00, 30 |
| Untargeted metabolomics: XCMS feature tables and diffreports per tissue and ion mode, run annotation sheets, randomised sample list, MSE runs as mzML | 40, 65 |
| Figure 1A artwork (schematic slide as PDF, heart drawing) | 95 (Figure 1A only) |

## Expected `data/` layout

The file names below are the names the scripts look for. Rename the original files to match, or link them.

```
data/
  metadata/
    donor_information.xlsx              donor workbook; sheets 'Original - Table 1' (used) and 'Vein Diagram - Table 1' (comparison only)
  rna/
    star_readspergene/                  <library>_ReadsPerGene.out.tab, 80 files; each name contains '-<donor><A|M>-', e.g. 'L2493-D01A-..._ReadsPerGene.out.tab'
                                        (A = epicardial fat, M = myocardium)
    star_logs/                          <library>_Log.final.out, 80 files, same naming
    counts_chm13.txt                    T2T-CHM13 featureCounts table (two header lines, then NAME, a second annotation column, one column per library)
  public/
    GSE334029/GSE334029_counts_80.csv.gz       GEO supplementary count matrix of GSE334029 (80 libraries)
    GSE334029/GSE334029_samples.soft           GEO sample records of GSE334029 (SOFT)
    GSE263644/GSE263644_counts.tsv.gz          gene_name + one column per sample
    GSE263644/GSE263644_gsm.soft               GEO sample records (SOFT)
    GSE179455/GSE179455_RawCounts.tsv.gz
    GSE125856/GSE125856_EAT_ALL_GEO.csv.gz, GSE125856_MAT_ALL_GEO.csv.gz, GSE125856_SAT_ALL_GEO.csv.gz
    HMDB/structures.sdf                        (or structures.zip)
    LIPIDMAPS/LMSD.sdf.zip
    zenodo_22911326/EAT_seurat_object.rds
  metabolomics/
    targeted/
      metab_EAT.xlsx, metab_myo.xlsx           core workbooks, targeted metabolomics (epicardial fat, myocardium; 47 donors each)
      lipid_EAT.xlsx, lipid_myo.xlsx           core workbooks, targeted lipidomics
    untargeted/
      xcms_EAT_POS.csv, xcms_EAT_NEG.csv, xcms_myo_POS.csv, xcms_myo_NEG.csv               full XCMS feature tables (mzmed, rtmed, one column per run)
      diffreport_EAT_POS.tsv, diffreport_EAT_NEG.tsv, diffreport_myo_POS.tsv, diffreport_myo_NEG.tsv   XCMS diffreports, same features
      run_annotation_EAT.xlsx, run_annotation_myo.xlsx                                    run name -> sample number and acquisition mode
      randomised_sample_list.xlsx                                                          sheet 'Randomized Sample List': sample number -> donor sample
      mse_mzml/                          MSE runs as mzML; epicardial-fat files named *adipose*_POS_*.mzML and *adipose*_NEG_*.mzML
  photos/
    <donor folder>/                      one folder per heart, name starting with the donor code (e.g. 'D10-...'); two photographs marked
                                         with a leading '*', and the masks: 'Anterior-mask.mat', 'Posterior-mask.mat' (heart outline) and
                                         'Anterior tissue...mat', 'Posterior tissue...mat' (exposed myocardium), MATLAB v7.3
  figure_assets/
    Figure1A_keynote.pdf, Figure1A_heart.webp
```

## Run order

`run_all.sh` runs every script in this order. Each script can also be run on its own once its inputs exist: `Rscript scripts/<name>.R` or `python3 scripts/<name>.py`. The numbers are labels, not the run order: script 94 runs before 99 and 99b, and 99b runs before 66 and 68; 101 runs after 68.

1. Donors, coverage and counts: 00, 00c, 02, 03, 05, 10, 11
2. Transcriptome: 20, 20c, 21, 22, 23, 24, 27, 28, 28b, 29c, 29d
3. Targeted and untargeted metabolome: 30, 31, 32, 33c, 34, 40, 41c
4. Annotation, composition and lysophospholipids: 63, 65, 79, 94, 99b, 99, 64, 66, 67, 67b, 68, 101
5. Manifest, replication, photographs and sensitivity analyses: 70, 70b, 80, 81, 82, 90, 96, 97
6. Figures: 94b, 95, 95b

Approximate run times on a 10-core laptop: under a minute for most scripts. About 5 to 30 minutes each for the permutation scripts (28b, 29c, 33c, 34, 41c, 64, 66, 67, 67b, 68, 80, 81, 82, 96, 97, 99b, 101). A few minutes for 90 (classifier on the photographs) and for 95/95b (600 dpi figures).

## Reproducibility notes

- Each script sets its random seed (`set.seed` in R; fixed generator seeds in Python). The permutation scripts that run in parallel use `RNGkind("L'Ecuyer-CMRG")` and `mclapply(..., mc.cores = 6)`. The random streams depend on the number of cores, so keep `mc.cores = 6` to reproduce the published permutation p-values exactly. With another value, p-values change within Monte Carlo error.
- The script headers record the decision rules, donor sets, gene and feature sets, models and thresholds as they were fixed before each analysis was run.
- Transcriptome donor sets: 40 donors were sequenced. Donor D55's myocardial library failed, so the primary set is 39 donors (both libraries pass QC). Coverage models use the 38 of these with a coverage mask (D17 has none).
- Coverage is always the mask-derived value (`05_coverage_from_masks.py`; `donor_metadata_masks.csv`). The coverage recorded in the donor workbook is read only for comparison.
- CAD coding: a workbook entry 'Y* (family)' means the donor had CAD and family history was noted in addition. It is coded CAD = yes in the paper (scripts 24, 27 'assumed', 70, 95b panel S3E, 99, 99b). `donor_metadata.csv` itself keeps a stricter coding, family history only = no, and the scripts recode where needed.
- Untargeted processing, primary order: half-minimum fill on raw intensities, then QC-LOESS ratio drift correction on raw, then quantile normalisation across the donor samples, then log2 (scripts 41c, 64, 68, 94, 96). Scripts 67 and 67b test other processing orders.
- The figures read some numbers from the logs of earlier scripts (for example 82, 80, 33c, 99b, 28, 29d, 31, 64, 67, 67b, 68). Run the upstream scripts before 95 and 95b.

## Scripts and what they produce

| Script | Purpose | Results, figures and tables |
|---|---|---|
| `00_metadata.py` | Donor metadata from the donor workbook, coding rules, cohort sets, confounder screen | `donor_metadata.csv`; BMI vs age, sex, diabetes, smoking (Results; Figure S3E) |
| `00c_cohort_selection_check.py` | RNA-seq donor flow: selection on epicardial-fat RNA integrity; sequenced vs not sequenced | Supporting Methods S1 (8 donors failed RIN, EAT RIN <= 5.2) |
| `02_cardiac_history.py` | Recorded heart disease; structural-heart-disease flag | `cardiac_history.csv`; exclusions of the structural-disease sensitivity analyses; Table S1 |
| `03_public_sample_tables.py` | Sample tables from the GEO SOFT records (GSE334029, GSE263644) | RIN; GSE263644 sample table for 80 and 82 |
| `05_coverage_from_masks.py` | Coverage = 100 x (1 - exposed-myocardium pixels / ventricular-surface pixels), from the masks | `coverage_from_masks.csv`, `donor_metadata_masks.csv`; coverage in every analysis; Figure 1B and 1D |
| `10_rna_counts_chain.py` | Library QC from STAR (strand, depth, mapping); check against the GEO matrix | `rna_library_qc.csv`; Figure S1A-C; Supporting Methods S4 |
| `11_rna_counts_folded.py` | Gene-count matrix (reverse strand, ERCC removed, PAR_Y folded) | `rna_counts_folded_60623.csv.gz`, input of all transcriptome scripts |
| `20_rna_de.R` | DESeq2, all 40 donors, with sensitivity models | Figure S3A-B (40-library rows) |
| `20c_rna_coverage_masks.R` | DESeq2 against mask-derived coverage | No gene at FDR < 0.1 for coverage (Results) |
| `21_rna_downstream.R` | GSEA, marker scores, cross-tissue co-variation and its nulls | Co-expressed random sets (14 to 15 %), all 50 Hallmark programs co-vary (median 0.47) (Results) |
| `22_rna_followup.R` | GEO characteristics vs donor workbook; RNA integrity; same-gene null | Robustness of the co-variation (Supporting Methods S4) |
| `23_rna_reference.R` | Primary model on T2T-CHM13 counts | Figure S3B (CHM13 vs Ensembl, r 0.92) |
| `24_rna_qcpass_set.R` | Primary DESeq2 model on the 39-donor set; marker and OXPHOS scores | Figure S3A (574 / 146 genes); OXPHOS vs cardiomyocyte score (Figure S6C) |
| `27_rna_cad_coding.R` | Hypertension and CAD as covariates, three CAD codings | Figure S3A (397 / 2 genes); Results |
| `28_rna_influence.R` | Single-donor influence; capped, ranked and log BMI | Figure S3A-B; Supporting Methods S4 |
| `28b_bmi_sample_permutation.R` | BMI gene programs, Smith donor permutation (2,000) | Figure 2A; Figure S6A; Results |
| `29c_coverage_from_masks.R` | Coverage gene programs, Smith donor permutation (500) | Figure 4A; Figure S4 |
| `29d_scores_coupling_masks.R` | Program scores vs coverage and BMI; EAT-myocardium coupling, random-set background, covariate robustness | Figure S9; Results (coupling, random myocardial sets, covariates) |
| `30_targeted_parse.py` | Parses the core's targeted workbooks (donor <-> injection, pooled QC) | input of 31-34, 64, 70, 94, 96 |
| `31_targeted_sample_qc.py` | The eight failed myocardial injections | Figure S5A-B; Supporting Methods S5 |
| `32_targeted_limma.R` | Targeted metabolome and lipidome vs BMI (count of nominal features, donor-row permutation) | Figure S7B (BMI) |
| `33c_targeted_efc_masks.R` | EAT targeted metabolome vs coverage, robustness variants | Figure S7B-C (99 of 349, p 0.021) |
| `34_lipid_coverage_masks.R` | Targeted lipidome vs coverage; LPC and LPE classes | Figure S7B (lipids) |
| `40_untargeted_parse.py` | Run -> donor map, XCMS tables | input of 41c, 63-68, 94, 96 |
| `41c_untargeted_limma_masks.R` | Untargeted metabolome vs BMI and coverage, processing variants | Figure S7B (1,384 of 4,876, p 0.010); Figure S5C-D (QC SD) |
| `63_untargeted_annotation_hmdb_lipidmaps.py` | Accurate-mass annotation (HMDB, LIPID MAPS; MSI level 3) | Figure S8A-B; annotation tables for the Supplementary Data file |
| `65_mse_lysophospholipid_fragments.py` | MSE head-group fragment co-elution for LPC/LPE candidates | Figure S8C; Table S2 |
| `79_reference_pseudobulk.R` | Pseudobulk of the single-nucleus reference per subject and cluster | input of 99 and 99b |
| `94_export_figure_data.R` | Per-donor program and marker scores, coupling with leave-one-out, sample intensity, lipid classes | `out/figures/data/`: Figure 4B-C, Figure 5 (r 0.60), Figure S7D; input of 99 |
| `99b_reference_marker_scores.R` | Cell-group marker scores from the reference; adjustment of the BMI programs for the adipocyte score | Figure 2B-C (adipocyte score r -0.35) |
| `99_composition_from_snRNA_reference.R` | Deconvolution against the reference (did not transfer to bulk data; reported as discarded) | Supporting Methods S4 |
| `64_lysophospholipid_structural_disease.R` | 88-feature LPC/LPE set vs coverage, all donors and without structural disease | Figure S8D |
| `66_lysophospholipid_genes.R` | 11 lysophospholipid-handling genes vs coverage | Supporting Methods S6 |
| `67_untargeted_normalisation_check.R`, `67b_raw_scale_then_log.R` | Processing-order variants of the untargeted coverage result | Figure S5E |
| `68_untargeted_composition_adjustment.R` | Untargeted coverage result adjusted for sample intensity and adipocyte score | Figure S7E-F |
| `101_metabolome_smith_procedure.R` | Metabolome and lipidome tests recomputed under the exposure-only, covariate-block and Smith permutation nulls | consistency check (conclusions unchanged) |
| `70_sample_manifest.py` | Sample manifest: donors, samples, analysis sets | `sample_manifest.xlsx`; Figure 1C; Table 1 |
| `70b_supplementary_donor_table.py` | De-identified donor table | Table S1 (Supplementary Data, donor metadata) |
| `80_replication_GSE263644.R` | Replication in GSE263644 (epicardial and thymic fat) | Figure 3A, 3C |
| `81_replication_categorical.R` | Replication in GSE179455 and GSE125856 | Figure 3A, 3C |
| `82_combined_cohorts.R` | Four-cohort combined test (Stouffer, donor-permutation nulls) | Figure 3A-B; Abstract (p 0.0035, 0.0020) |
| `90_photo_coverage_check.py` | Masks checked against photograph colour (classifier trained on other donors) | Figure S2A, S2C; Methods (r 0.86, 0.93) |
| `96_sensitivity_structural_disease.R` | Main results without donors with structural heart disease | Figure S3C; Figure S4 (n = 32) |
| `97_obese_vs_lean_like_for_like.R` | Obese vs lean group contrast in this cohort | Figure S3D |
| `94b_export_supplementary_figure_data.R` | Run medians and QC SD before and after drift correction; cardiomyocyte and OXPHOS scores | Figure S5C-D; Figure S6B-C |
| `95_make_figures.py` | Figures 1 to 5, Figure S7, Table 1 | `out/figures/`, `out/figures/source_data/` |
| `95b_make_supplementary_figures.py` | Figures S1 to S6, S8, S9 | `out/figures/`, `out/figures/panels/`, `out/figures/source_data/` |
