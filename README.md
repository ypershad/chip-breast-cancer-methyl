# Clonal haematopoiesis and distant metastasis in breast cancer: analysis code

Code behind the figures of a study of clonal haematopoiesis of indeterminate potential (CHIP), blood DNA methylation and distant metastasis in women with breast cancer.

This repository holds **code only**. It contains no participant data, no results, no figures, no methylation objects and no reference or weight files.

## Contents

- [Repository layout](#repository-layout)
- [What is not here](#what-is-not-here)
- [Running the code](#running-the-code)
- [Software](#software)
- [Conventions](#conventions)
- [Figure 1: CHIP and prior therapy](#figure-1-chip-and-prior-therapy)
- [Figure 2: CHIP and distant metastasis](#figure-2-chip-and-distant-metastasis)
- [Figure 3: Blood DNA methylation](#figure-3-blood-dna-methylation)
  - [Methylation pipeline](#methylation-pipeline)
  - [Quality control and phenotype files](#quality-control-and-phenotype-files)
  - [Epigenome-wide association study](#epigenome-wide-association-study)
  - [Artefact screen](#artefact-screen)
  - [Panel A: volcano plots](#panel-a-volcano-plots)
  - [Panel B: CpGs shared between DNMT3A and TET2 carriers](#panel-b-cpgs-shared-between-dnmt3a-and-tet2-carriers)
  - [Panel C: cytokine gene sets](#panel-c-cytokine-gene-sets)
  - [Panel D: tumour-infiltrating clonal haematopoiesis](#panel-d-tumour-infiltrating-clonal-haematopoiesis)
  - [Panels E and F: epigenetic clocks](#panels-e-and-f-epigenetic-clocks)
- [Figure 4: TERT genotype](#figure-4-tert-genotype)
- [Panel index](#panel-index)
- [Licence](#licence)

## Repository layout

```
bc-chip-metastasis/
├── README.md
├── LICENSE                              MIT
├── .gitignore                           blocks data, results and figures
├── figure1_chip_and_therapy/
├── figure2_chip_and_metastasis/
├── figure3_blood_methylation/
│   ├── 00_methylation_pipeline/         cloud workflows that build the methylation objects
│   ├── 01_qc_and_phenotypes/
│   ├── 02_ewas/
│   ├── 03_artefact_screen/
│   ├── panelA_volcano/
│   ├── panelB_shared_cpgs/
│   ├── panelC_cytokine_gene_sets/
│   ├── panelD_tumour_infiltrating_ch/
│   └── panelEF_epigenetic_clocks/
└── figure4_tert/
```

Supplementary figures sit with the main figure they extend. The [panel index](#panel-index) lists every panel and its script.

## What is not here

- **Participant data.** Clinical data, CHIP calls and blood methylation are individual-level and controlled-access. None of it is in this repository.
- **Results and intermediate files.** No tables, model outputs, methylation objects, figures, reference matrices or score weights are included.
- **Upstream steps.** Cohort construction, CHIP calling, germline genotype extraction and the descriptive analyses were run in a secure cloud workspace and are kept in a private repository. Script headers refer to these as "notebook NN". The scripts here start from the analysis tables those steps produce.
- **Panels drawn upstream.** Figure 1A–F, Supplementary Figure 1A, Supplementary Figure 3B and Table S1 were produced outside this code and have no script here.
- **Collaborator analyses.** The tumour RNA-seq and genotype models in Figure 4C–E were fitted by a collaborator. The scripts here read those summary statistics and draw the panels; they do not refit anything.

Public inputs that the code downloads or expects: TCGA and CPTAC-3 tumour methylation arrays from the NCI Genomic Data Commons, clonal haematopoiesis calls for those cohorts (Buttigieg et al. 2025), blood CHIP EWAS summary statistics (Kirmani et al. 2025), MSigDB Hallmark gene sets, the Zhou-lab HM450 hg38 manifest, and biolearn clock coefficient files.

## Running the code

The folders here are arranged for reading, not for running in place. Scripts were written against three working folders and still use those paths:

| Scripts in | Expect to run from | Notes |
|---|---|---|
| `figure1_*`, `figure2_*`, `figure4_*` | `~/bc_chip_local/` with the scripts in `scripts/` | Several scripts `source()` `bc_chip_18_km_styled.R` from that folder. |
| `figure3_blood_methylation/` except panel D | an `ewas/` folder with the scripts in `scripts/` | The artefact-screen scripts `source("scripts/hit_screen_functions.R")`. |
| `figure3_blood_methylation/panelD_*` | `~/Desktop/tcga_methyl/` with the scripts in `scripts/` | |

To rerun, copy the scripts into a `scripts/` folder of the matching working directory, or edit the path variables at the top of each script. Input paths are placeholders for files that are not distributed. The label of the main sequencing run is read from the `BC_MAIN_RUN_ID` environment variable.

## Software

R 4.3.2 with survival 3.5-8, DSS 2.50.1, bsseq 1.38.0, TCA 1.2.1, EpiDISH 2.18.0, DESeq2 1.42.1, data.table 1.15.4 and ggplot2 3.5.2. Python 3 is used for the two manifest scripts. Where a script needs preranked gene-set enrichment, the test is written out in the script (weighted Kolmogorov–Smirnov statistic against random gene sets of equal size).

## Conventions

- **Follow-up from the blood draw.** CHIP is measured at the draw, which usually follows diagnosis. Survival models start the clock at the draw, are restricted to women event-free at the draw, and adjust for age at draw, years from diagnosis to draw, stage and receptor subtype.
- **Outcomes.** `met` is distant metastasis with death censored. `dmfs` is distant metastasis or death.
- **CHIP.** Variant allele fraction (VAF) ≥ 2%. Clone size uses the largest clone.
- **TERT variant.** rs2853677. BioVU analyses compare G/G with A carriers. Collaborator objects are coded per A allele and are sign-flipped on loading so results read per G allele.
- **Methylation site filters.** CpG inside the capture target regions, ≥ 5 reads in ≥ 75% of analysed samples, and a cap on mean coverage.
- **Date suffixes.** A suffix such as `_12182026` (MMDDYYYY) marks the data freeze a script belongs to.

---

## Figure 1: CHIP and prior therapy

Folder: [`figure1_chip_and_therapy/`](figure1_chip_and_therapy/)

| Panel | Script | What it does |
|---|---|---|
| Fig. 1G | [bc_chip_17_chemo_vs_endocrine_by_time.R](figure1_chip_and_therapy/bc_chip_17_chemo_vs_endocrine_by_time.R) | CHIP prevalence by time since chemotherapy and since the start of endocrine therapy. Logistic models adjusted for age at draw (spline), race, stage and receptor subtype. |
| Fig. S1B | [bc_chip_17b_chemo_endocrine_exclusive.R](figure1_chip_and_therapy/bc_chip_17b_chemo_endocrine_exclusive.R) | Sensitivity analysis with mutually exclusive groups: chemotherapy only, endocrine only, both, neither. |

## Figure 2: CHIP and distant metastasis

Folder: [`figure2_chip_and_metastasis/`](figure2_chip_and_metastasis/)

| Panel | Script | What it does |
|---|---|---|
| Fig. 2A–B, S2A–B | [bc_chip_18_km_styled.R](figure2_chip_and_metastasis/bc_chip_18_km_styled.R) | Kaplan–Meier plotting functions and panels: clone size, driver gene, stage, receptor subtype. Other scripts source it. |
| Fig. 2A–B, S2A–B | [bc_chip_19_survival_from_draw.R](figure2_chip_and_metastasis/bc_chip_19_survival_from_draw.R) | Re-runs script 18 with follow-up starting at the blood draw. |
| Fig. 2C | [bc_chip_28_variant_number.R](figure2_chip_and_metastasis/bc_chip_28_variant_number.R) | No CHIP vs one variant vs two or more: Kaplan–Meier curves and the variant-number rows of the forest. |
| Fig. 2D | [bc_chip_20_forest_dmfs_from_draw.R](figure2_chip_and_metastasis/bc_chip_20_forest_dmfs_from_draw.R) | Adjusted hazard ratios for any CHIP and by clone size. |
| Fig. 2D | [bc_chip_21_forest_from_draw_reference.R](figure2_chip_and_metastasis/bc_chip_21_forest_from_draw_reference.R) | Driver-gene rows, with the reference group shown. Defines the model reused by later scripts. |
| Fig. 2D | [bc_chip_26_forest_mutation_pattern.R](figure2_chip_and_metastasis/bc_chip_26_forest_mutation_pattern.R) | Single-variant and co-occurring mutation patterns, each against women without CHIP. |
| Fig. 2D | [bc_chip_27_dnmt3a_tet2_cooperation.R](figure2_chip_and_metastasis/bc_chip_27_dnmt3a_tet2_cooperation.R) | Tests whether DNMT3A + TET2 differs from other pairs of variants. |
| Fig. 2E | [bc_chip_44_met_sites.R](figure2_chip_and_metastasis/bc_chip_44_met_sites.R) | Frequency of each metastatic site in carriers and non-carriers. Wilson intervals; two-sided Fisher exact tests, unadjusted. |
| Fig. 2F | [bc_chip_46_bone_mets_vs_nochip.R](figure2_chip_and_metastasis/bc_chip_46_bone_mets_vs_nochip.R) | Bone metastasis by CHIP status, clone size, driver gene and variant number, against women without CHIP. |
| Fig. S2C | [bc_chip_42_age_stratified_forest.R](figure2_chip_and_metastasis/bc_chip_42_age_stratified_forest.R) | Hazard ratios stratified by age at draw, with interaction tests. |

## Figure 3: Blood DNA methylation

Folder: [`figure3_blood_methylation/`](figure3_blood_methylation/)

Order of work: methylation pipeline → quality control and phenotype files → EWAS → artefact screen → panels.

### Methylation pipeline

Folder: [`00_methylation_pipeline/`](figure3_blood_methylation/00_methylation_pipeline/). Runs on the cloud workspace. Input is per-sample cytosine reports; output is one HDF5-backed BSseq object per chromosome, plus blood cell fractions.

| File | What it does |
|---|---|
| [make_bsseq_objects.7.wdl](figure3_blood_methylation/00_methylation_pipeline/make_bsseq_objects.7.wdl) | Workflow: finds cytosine reports, splits by chromosome, builds BSseq objects. |
| [bsseq_generation_v2.R](figure3_blood_methylation/00_methylation_pipeline/bsseq_generation_v2.R) | Per-chromosome object builder called by the workflow. |
| [run_epidish.2.wdl](figure3_blood_methylation/00_methylation_pipeline/run_epidish.2.wdl) | Cell-type deconvolution workflow. |
| [epidish_extract_per_chr.R](figure3_blood_methylation/00_methylation_pipeline/epidish_extract_per_chr.R) | Pulls methylation at the reference CpGs, one chromosome. |
| [epidish_gather.R](figure3_blood_methylation/00_methylation_pipeline/epidish_gather.R) | Gathers chromosomes and runs EpiDISH (robust partial correlations). |

### Quality control and phenotype files

Folder: [`01_qc_and_phenotypes/`](figure3_blood_methylation/01_qc_and_phenotypes/)

| Script | What it does |
|---|---|
| [qc_bsseq_chr.R](figure3_blood_methylation/01_qc_and_phenotypes/qc_bsseq_chr.R), [run_qc_all.sh](figure3_blood_methylation/01_qc_and_phenotypes/run_qc_all.sh) | Per-chromosome integrity checks, per-sample coverage and per-locus summaries. |
| [qc_combine.R](figure3_blood_methylation/01_qc_and_phenotypes/qc_combine.R) | Genome-wide sample QC and the sample exclusion list. |
| [make_ewas_pheno.R](figure3_blood_methylation/01_qc_and_phenotypes/make_ewas_pheno.R) | Builds the analysis phenotype file and analysis-set flags. |
| [make_added_pheno_12182026.R](figure3_blood_methylation/01_qc_and_phenotypes/make_added_pheno_12182026.R), [make_pheno_12182026.R](figure3_blood_methylation/01_qc_and_phenotypes/make_pheno_12182026.R) | Add non-carriers and replicate samples for the final freeze. |
| [epidish_local_extract_chr.R](figure3_blood_methylation/01_qc_and_phenotypes/epidish_local_extract_chr.R), [epidish_local_rpc.R](figure3_blood_methylation/01_qc_and_phenotypes/epidish_local_rpc.R) | Local equivalents of the deconvolution workflow, with the robust-partial-correlation method written out. |

### Epigenome-wide association study

Folder: [`02_ewas/`](figure3_blood_methylation/02_ewas/)

Model per CpG: arcsine-transformed methylation ~ metastasis + age at draw + stage + receptor subtype + blood cell proportions + largest-clone VAF (DSS `DMLfit.multiFactor`), with a Wald test on the metastasis coefficient. Regions are called with `callDMR`.

| Script | What it does |
|---|---|
| [dss_ewas_chr.R](figure3_blood_methylation/02_ewas/dss_ewas_chr.R) | Core script: site filters, model fit, Wald test and region calling for one chromosome. |
| [run_ewas_12182026.sh](figure3_blood_methylation/02_ewas/run_ewas_12182026.sh) | Runs one chromosome of one analysis set on the final objects. |
| [run_slices.sh](figure3_blood_methylation/02_ewas/run_slices.sh), [dmr_from_parts.R](figure3_blood_methylation/02_ewas/dmr_from_parts.R) | Resumable genome-wide run in slices, then binding slices and calling regions. |
| [apply_target_bed.R](figure3_blood_methylation/02_ewas/apply_target_bed.R) | Restricts a finished run to the capture targets without refitting. |
| [dss_ewas_merge.R](figure3_blood_methylation/02_ewas/dss_ewas_merge.R) | Merges chromosomes: genome-wide FDR, genomic inflation, hit list and region table. |
| [dmr_superset_effects.R](figure3_blood_methylation/02_ewas/dmr_superset_effects.R) | Union of regions across carrier groups with the adjusted difference in each group. |

### Artefact screen

Folder: [`03_artefact_screen/`](figure3_blood_methylation/03_artefact_screen/)

Some apparent hits reflect a sequence or mapping difference between women, not methylation. The screen flags a CpG when methylation tracks relative read depth, falls into discrete clusters, or has low coverage.

| Script | What it does |
|---|---|
| [hit_screen_extract.R](figure3_blood_methylation/03_artefact_screen/hit_screen_extract.R) | Per-woman read counts at every suggestive CpG and every CpG in a called region. |
| [hit_screen_score.R](figure3_blood_methylation/03_artefact_screen/hit_screen_score.R) | Scores and flags each hit. |
| [hit_screen_functions.R](figure3_blood_methylation/03_artefact_screen/hit_screen_functions.R) | The same measures as functions, for many CpGs at once. |
| [hit_screen_extract_shared.R](figure3_blood_methylation/03_artefact_screen/hit_screen_extract_shared.R), [hit_screen_shared_and_volcano.R](figure3_blood_methylation/03_artefact_screen/hit_screen_shared_and_volcano.R) | Screen for the CpGs shown in panel B and the coloured points of panel A. |

### Panel A: volcano plots

Folder: [`panelA_volcano/`](figure3_blood_methylation/panelA_volcano/). Draws Fig. 3A (DNMT3A and TET2 carriers) and Fig. S3A (all CHIP carriers).

| Script | What it does |
|---|---|
| [plot_volcano_12182026.R](figure3_blood_methylation/panelA_volcano/plot_volcano_12182026.R) | Volcano plots. Coloured points pass the suggestive P threshold or lie in a called region; outlined points lie in a region; red points are the labelled lead CpGs outside regions. |
| [plot_volcano_styled.R](figure3_blood_methylation/panelA_volcano/plot_volcano_styled.R) | Earlier version that defines the selection rules and writes the gene annotation the script above reads. |

### Panel B: CpGs shared between DNMT3A and TET2 carriers

Folder: [`panelB_shared_cpgs/`](figure3_blood_methylation/panelB_shared_cpgs/). Draws Fig. 3B.

| Script | What it does |
|---|---|
| [plot_overlap_dnmt3a_tet2.R](figure3_blood_methylation/panelB_shared_cpgs/plot_overlap_dnmt3a_tet2.R) | Finds CpGs nominally associated with metastasis in both carrier groups and sorts them into four direction groups. |
| [enrichment_shared_cpgs.R](figure3_blood_methylation/panelB_shared_cpgs/enrichment_shared_cpgs.R) | Annotates the shared CpGs with genes and genomic context. |
| [plot_shared_cpgs_scatter.R](figure3_blood_methylation/panelB_shared_cpgs/plot_shared_cpgs_scatter.R) | Scatter of the effect in DNMT3A carriers against the effect in TET2 carriers. |

### Panel C: cytokine gene sets

Folder: [`panelC_cytokine_gene_sets/`](figure3_blood_methylation/panelC_cytokine_gene_sets/). Draws Fig. 3C and Fig. S3C.

Gene score: mean EWAS z-statistic over promoter CpGs, for genes with at least three CpGs, standardised within deciles of CpG count.

| Script | What it does |
|---|---|
| [gene_set_enrichment.R](figure3_blood_methylation/panelC_cytokine_gene_sets/gene_set_enrichment.R) | Promoter gene scores and ranked gene-set enrichment per analysis set. |
| [cytokine_gsea_12182026.R](figure3_blood_methylation/panelC_cytokine_gene_sets/cytokine_gsea_12182026.R) | Tests the three pre-specified sets (IL-6, IL-1β and IL-18 production) in non-carriers, all CHIP, DNMT3A and TET2. |
| [plot_cytokine_enrichment_12182026.R](figure3_blood_methylation/panelC_cytokine_gene_sets/plot_cytokine_enrichment_12182026.R) | Dot plot for Fig. 3C. |
| [plot_cytokine_enrichment.R](figure3_blood_methylation/panelC_cytokine_gene_sets/plot_cytokine_enrichment.R) | Dot plot of the wider family of interleukin gene sets for Fig. S3C. |

### Panel D: tumour-infiltrating clonal haematopoiesis

Folder: [`panelD_tumour_infiltrating_ch/`](figure3_blood_methylation/panelD_tumour_infiltrating_ch/). Draws Fig. 3D from public TCGA and CPTAC-3 tumour methylation arrays.

Tumours are deconvolved into epithelial, fibroblast, lymphoid and myeloid compartments (hierarchical EpiDISH). Cell-type-specific effects of tumour-infiltrating clonal haematopoiesis (TI-CH) are estimated with TCA, by driver gene, and compared with published blood CHIP effects at the same CpGs.

| Step | Script | What it does |
|---|---|---|
| 1 | [pancan_make_manifest.py](figure3_blood_methylation/panelD_tumour_infiltrating_ch/pancan_make_manifest.py), [pancan_download.sh](figure3_blood_methylation/panelD_tumour_infiltrating_ch/pancan_download.sh) | TCGA manifest (carriers plus matched non-carriers) and download from the Genomic Data Commons. |
| 1 | [cptac3_make_manifest.py](figure3_blood_methylation/panelD_tumour_infiltrating_ch/cptac3_make_manifest.py), [cptac3_download.sh](figure3_blood_methylation/panelD_tumour_infiltrating_ch/cptac3_download.sh) | The same for CPTAC-3. |
| 2 | [pancan_01_load_fractions.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/pancan_01_load_fractions.R) | Loads TCGA beta values and estimates cell fractions. |
| 2 | [cptac3_00_build_matrix.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/cptac3_00_build_matrix.R), [cptac3_01_replication.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/cptac3_01_replication.R) | Builds the CPTAC-3 matrix on shared probes and estimates cell fractions. |
| 3 | [tich_01_derive.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_01_derive.R) | Cell-type-specific TI-CH effects genome-wide; defines the probe set common to both cohorts. |
| 3 | [tich_07a_universe_extract.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_07a_universe_extract.R), [tich_07b_tumour_tca.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_07b_tumour_tca.R) | CpG universe for the blood–tumour comparison and gene-specific TCA in tumour cell types. |
| 4 | [tich_10a_kirmani_tumour_tca.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_10a_kirmani_tumour_tca.R) | TCA at the CpGs reported by the published blood CHIP EWAS. |
| 4 | [tich_10b_plot_blood_vs_tumour_tca.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_10b_plot_blood_vs_tumour_tca.R) | Blood effect against tumour TI-CH effect by gene and cell type; writes the correlations. |
| 5 | [tich_10c_kirmani_permutation.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_10c_kirmani_permutation.R) | Permutation test: clonal haematopoiesis status shuffled within cancer type. |
| 5 | [tich_10d_plot_kirmani_forest.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_10d_plot_kirmani_forest.R) | Forest of Spearman correlations for Fig. 3D. |

### Panels E and F: epigenetic clocks

Folder: [`panelEF_epigenetic_clocks/`](figure3_blood_methylation/panelEF_epigenetic_clocks/). Draws Fig. 3E, Fig. 3F, Fig. S4 and Fig. S5.

Clocks are computed from sequencing counts at array CpG positions inside the capture targets. Age acceleration is the residual of each clock on age at blood draw, per standard deviation.

| Panel | Script | What it does |
|---|---|---|
| upstream | [clock_probe_counts_chr.R](figure3_blood_methylation/panelEF_epigenetic_clocks/clock_probe_counts_chr.R) | Read counts at clock CpGs, one chromosome. |
| upstream | [clocks_compute.R](figure3_blood_methylation/panelEF_epigenetic_clocks/clocks_compute.R) | Computes the clocks and reports CpG coverage per clock. |
| upstream | [clocks_association_12182026.R](figure3_blood_methylation/panelEF_epigenetic_clocks/clocks_association_12182026.R) | Logistic and Cox models of age acceleration against metastasis; replicate-pair reproducibility. |
| Fig. 3E | [plot_clocks_main_12182026.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_main_12182026.R) | Odds ratio per SD of age acceleration for each clock, entire cohort and CHIP carriers. |
| Fig. 3F, S5 | [plot_clocks_km_12182026.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_km_12182026.R) | Kaplan–Meier curves by GrimAge2 acceleration (median split), overall and by CHIP status. |
| Fig. S4 | [clocks_association.R](figure3_blood_methylation/panelEF_epigenetic_clocks/clocks_association.R), [clocks_chemo_analysis.R](figure3_blood_methylation/panelEF_epigenetic_clocks/clocks_chemo_analysis.R) | Carrier-only models and the sample table used for the distribution plots. |
| Fig. S4 | [plot_clocks_styled.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_styled.R) | Age acceleration by timing of metastasis relative to the blood draw. |

## Figure 4: TERT genotype

Folder: [`figure4_tert/`](figure4_tert/)

| Panel | Script | What it does |
|---|---|---|
| Fig. 4A | [bc_chip_25_km_tert_by_chip.R](figure4_tert/bc_chip_25_km_tert_by_chip.R) | Kaplan–Meier curves for TERT G/G vs A carrier by CHIP status. |
| Fig. 4B | [bc_chip_23_germline_il6r_tert_stratified.R](figure4_tert/bc_chip_23_germline_il6r_tert_stratified.R) | Hazard ratios by genotype across CHIP status, clone size and driver gene, against one common reference. |
| Fig. 4C–D | [bc_chip_41_cptac_tert_rs2853677.R](figure4_tert/bc_chip_41_cptac_tert_rs2853677.R) | CPTAC: genotype against metastatic stage and against tumour-infiltrating clonal haematopoiesis, from collaborator model outputs, re-expressed per G allele. |
| Fig. 4E, S6 | [bc_chip_52_cptac_tert_ch_specific_waterfall.R](figure4_tert/bc_chip_52_cptac_tert_ch_specific_waterfall.R) | CPTAC tumour RNA-seq: screens all Hallmark gene sets for a G-allele effect that differs by clonal haematopoiesis group. Preranked enrichment with Benjamini–Hochberg correction across sets. |
| Fig. 4E, S6 | [bc_chip_53_plot_cptac_tert_noch_vs_ch.R](figure4_tert/bc_chip_53_plot_cptac_tert_noch_vs_ch.R) | Draws the enrichment scores by group: the top sets for Fig. 4E and all sets for Fig. S6. |

## Panel index

| Panel | Script |
|---|---|
| Fig. 1A–F | not in this repository |
| Fig. 1G | [bc_chip_17](figure1_chip_and_therapy/bc_chip_17_chemo_vs_endocrine_by_time.R) |
| Fig. 2A–B | [bc_chip_18](figure2_chip_and_metastasis/bc_chip_18_km_styled.R), [bc_chip_19](figure2_chip_and_metastasis/bc_chip_19_survival_from_draw.R) |
| Fig. 2C | [bc_chip_28](figure2_chip_and_metastasis/bc_chip_28_variant_number.R) |
| Fig. 2D | [bc_chip_20](figure2_chip_and_metastasis/bc_chip_20_forest_dmfs_from_draw.R), [21](figure2_chip_and_metastasis/bc_chip_21_forest_from_draw_reference.R), [26](figure2_chip_and_metastasis/bc_chip_26_forest_mutation_pattern.R), [27](figure2_chip_and_metastasis/bc_chip_27_dnmt3a_tet2_cooperation.R), [28](figure2_chip_and_metastasis/bc_chip_28_variant_number.R) |
| Fig. 2E | [bc_chip_44](figure2_chip_and_metastasis/bc_chip_44_met_sites.R) |
| Fig. 2F | [bc_chip_46](figure2_chip_and_metastasis/bc_chip_46_bone_mets_vs_nochip.R) |
| Fig. 3A | [plot_volcano_12182026.R](figure3_blood_methylation/panelA_volcano/plot_volcano_12182026.R) |
| Fig. 3B | [plot_shared_cpgs_scatter.R](figure3_blood_methylation/panelB_shared_cpgs/plot_shared_cpgs_scatter.R) |
| Fig. 3C | [plot_cytokine_enrichment_12182026.R](figure3_blood_methylation/panelC_cytokine_gene_sets/plot_cytokine_enrichment_12182026.R) |
| Fig. 3D | [tich_10d_plot_kirmani_forest.R](figure3_blood_methylation/panelD_tumour_infiltrating_ch/tich_10d_plot_kirmani_forest.R) |
| Fig. 3E | [plot_clocks_main_12182026.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_main_12182026.R) |
| Fig. 3F | [plot_clocks_km_12182026.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_km_12182026.R) |
| Fig. 4A | [bc_chip_25](figure4_tert/bc_chip_25_km_tert_by_chip.R) |
| Fig. 4B | [bc_chip_23](figure4_tert/bc_chip_23_germline_il6r_tert_stratified.R) |
| Fig. 4C–D | [bc_chip_41](figure4_tert/bc_chip_41_cptac_tert_rs2853677.R) |
| Fig. 4E | [bc_chip_52](figure4_tert/bc_chip_52_cptac_tert_ch_specific_waterfall.R), [bc_chip_53](figure4_tert/bc_chip_53_plot_cptac_tert_noch_vs_ch.R) |
| Fig. S1A | not in this repository |
| Fig. S1B | [bc_chip_17b](figure1_chip_and_therapy/bc_chip_17b_chemo_endocrine_exclusive.R) |
| Fig. S2A–B | [bc_chip_18](figure2_chip_and_metastasis/bc_chip_18_km_styled.R), [bc_chip_19](figure2_chip_and_metastasis/bc_chip_19_survival_from_draw.R) |
| Fig. S2C | [bc_chip_42](figure2_chip_and_metastasis/bc_chip_42_age_stratified_forest.R) |
| Fig. S3A | [plot_volcano_12182026.R](figure3_blood_methylation/panelA_volcano/plot_volcano_12182026.R) |
| Fig. S3B | not in this repository |
| Fig. S3C | [plot_cytokine_enrichment.R](figure3_blood_methylation/panelC_cytokine_gene_sets/plot_cytokine_enrichment.R) |
| Fig. S4 | [plot_clocks_styled.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_styled.R) |
| Fig. S5 | [plot_clocks_km_12182026.R](figure3_blood_methylation/panelEF_epigenetic_clocks/plot_clocks_km_12182026.R) |
| Fig. S6 | [bc_chip_53](figure4_tert/bc_chip_53_plot_cptac_tert_noch_vs_ch.R) |

## Licence

The code is released under the MIT licence; see [LICENSE](LICENSE). The licence covers the code only.
