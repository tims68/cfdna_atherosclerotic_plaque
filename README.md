# Atherosclerotic plaque-derived cell-free DNA is detectable in the circulation and elevated in patients with coronary artery disease

Analysis code for the main figures.

This study identifies a DNA methylation signature
specific to human atherosclerotic plaque and asks whether it can be detected in
cell-free DNA (cfDNA) in the plasma of patients with suspected CAD.

All code lives in a single script, [`Scripts_plaque_biomarker_paper.R`](Scripts_plaque_biomarker_paper.R), organised
by figure. Panels A of Figures 1, 2, 4 and 5 are schematics and have no code.

## Cohorts

| Cohort | Use |
| --- | --- |
| **Athero-Express (AE)** | Carotid endarterectomy plaques. n=464 (135 women, 329 men) for discovery; a further n=190 (32 women, 158 men) as internal validation; n=371 with matched bulk RNA-seq; n=46 with single-cell RNA-seq. |
| **External plaque datasets** | One carotid plaque dataset (n=19) and two paired aortic datasets representing advanced (n=15) and early (n=15) lesions. |
| **UCORBIO** | Patients with suspected CAD undergoing coronary angiography. n=52 with whole-genome methylation sequencing of plasma cfDNA; n=322 with the ddPCR assay (52 of whom overlap). |

Plaque methylation was measured on the Infinium HumanMethylation450 BeadChip
(423,207 CpGs after QC). The reference atlas comprises 26 published human cell
types and tissues.

## What each figure shows

| Figure | Analysis |
| --- | --- |
| **1** | Define the plaque signature by adding carotid plaque methylation to the reference atlas, select the CpGs uniquely unmethylated in plaque, and validate them in four independent plaque datasets. |
| **2** | Trace the signature back to a plaque cell type, using the atlas, bulk plaque RNA-seq and single-cell plaque RNA-seq. |
| **3** | Deconvolute whole-genome methylation sequencing of plasma cfDNA and compare estimated plaque-derived cfDNA (p-cfDNA) between patients with and without CAD. |
| **4** | Show that the three lead CpGs are plaque-specific in tissue, by microarray and by droplet digital PCR (ddPCR). |
| **5** | Measure the same three CpGs in plasma cfDNA by ddPCR and compare patients with and without CAD. |

### Figure 1
- **1B** Methylation atlas: 2,475 CpGs unmethylated in a cell-type-specific manner (up to 100 per cell type) across 27 cell types including plaque.
- **1C** Random forest classifier of sample origin, adding plaque-specific CpGs in order of decreasing specificity. Performance plateaus at **63 CpGs** (AUC=0.98), which become the plaque signature.
- **1D** Permutation validation in the internal AE replication set: 1,000 random sets of 63 CpGs (blue) and 1,000 sets drawn from CpGs differentially methylated between plaque and other cell types (orange), against the observed signature (red dashed line).
- **1E** The same permutation validation in the three external datasets.
- **1F** The 63 signature CpGs across all five plaque datasets and all reference cell types.

### Figure 2
- **2B** The 63 signature CpGs across the eight cell types expected in plaque.
- **2C** The 12 signature CpGs specifically hypomethylated in vascular SMCs (limma contrast against the other seven cell types, methylation difference >15% and P-adj<0.05).
- **2D** GO enrichment of the 98 genes whose expression rises as those 12 CpGs lose methylation.
- **2E** UMAP of 4,948 single cells from carotid plaques.
- **2F** Module score of the SMC-associated genes per plaque cell population.

### Figure 3
Figure 3 opens by assembling the deconvolution atlas — the top 63 most
specifically *hypo*methylated CpGs for each sorted reference cell type, with the
63-CpG plaque signature standing in for plaque — and then running the
deconvolution: non-negative least squares per sample against that atlas, over
the CpGs the atlas and the cfDNA methylomes share. Using hypomethylated markers
only, 63 per cell type, matches the plaque signature in both direction and size,
so no cell type is over-represented relative to plaque.

- **3A** Total cfDNA concentration, CAD vs no CAD.
- **3B** Cell type origin of cfDNA across the cohort.
- **3C** p-cfDNA, CAD vs no CAD.
- **3D** p-cfDNA by extent of atherosclerosis (no / 1-vessel / 3-vessel CAD), with a linear model on the number of diseased vessels.
- **3E** Cardiomyocyte-derived cfDNA, as a comparison.
- **3F** Targeted FAM101A methylation in the same plasma samples.

### Figure 4
- **4B–D** Microarray methylation of the three lead CpGs in PBMCs, heart and plaque.
- **4E–G** The same three CpGs measured by ddPCR.
- **4H–J** ddPCR in plaque-derived SMC-like myofibroblasts vs plaque endothelial cells.

### Figure 5
- **5B** Unmethylated cg10604646 in plasma, CAD vs no CAD.
- **5C** The same measure by extent of atherosclerosis, with a linear model on the number of diseased vessels.
- **5D** Combined signal across all three CpGs.

## Conventions

Methylation is stored as a **beta value** (0 = fully unmethylated, 1 = fully
methylated). The plaque signature is a set of *un*methylated marks, so the
figures almost always plot `1 - beta`. In the ddPCR assay the FAM probe detects
methylated and the VIC probe unmethylated sequences; the p-cfDNA readout is the
unmethylated fraction multiplied by the sample's cfDNA concentration, giving
ng/ml plasma.

The three lead CpGs are referred to in the script as:

| Alias | CpG | Selected for |
| --- | --- | --- |
| `CPG1` | cg12633739 | Highest plaque specificity in tissue |
| `CPG2` | cg24060527 | Highest plaque specificity in tissue |
| `CPG3` | cg10604646 | Strongest CAD association in circulation |


## Input objects

The script starts from processed objects. The objects it expects, by figure:

### Figure 1

| Object | Contents |
| --- | --- |
| `atlas_raw` | One row per CpG; column `cpgs` plus one column per reference cell type and a `Plaques` column (mean beta over the 464 discovery plaques). |
| `atlas_beta_samples` | CpGs × individual samples (not averaged), column names like `Plaques_1`, `Monocytes_3`. |
| `atlas_carotid_ae`, `atlas_carotid_val`, `atlas_aortic_adv`, `atlas_aortic_early` | CpGs × cell type, with the `Plaques` column replaced by the internal AE replication set (n=190), the external carotid set (n=19), and the advanced (n=15) and early (n=15) aortic sets. |
| `betas_carotid_ae`, `betas_carotid_val`, `betas_aortic_adv`, `betas_aortic_early` | Per-dataset beta values with a `Plaque` column, used for the cross-dataset comparison in Figure 1F. |

### Figure 2

| Object | Contents |
| --- | --- |
| `signature_row_order` | Row ordering used for the Figure 2B heatmap. |
| `rna_counts` | Bulk plaque RNA-seq counts (genes × samples, n=371 plaques). |
| `rna_meta` | Sample table for `rna_counts`; carries one column per signature CpG holding that sample's beta value. |
| `gene_meta` | Gene annotation with columns `ensemble_id`, `SYMBOL`, `chr`. |
| `plaque_sc` | Seurat object, single-cell plaque RNA-seq (46 plaques, 4,948 cells). |

### Figure 3

| Object | Contents |
| --- | --- |
| `deconv_atlas_raw` | Reference methylation atlas used for deconvolution: column `cpgs` plus one column per sorted cell type and a `Plaques` column. |
| `cfdna_betas` | CpGs × samples matrix of plasma cfDNA beta values (missing values imputed with MICE), with CpG ids as row names. |
| `cfdna_clinical` | Clinical table for the UCORBIO whole-genome methylation cohort (n=52), including `cfDNA.(ng/ml.plasma)`, `Conclusion` (No CAD / 1-vessel CAD / 3-vessel CAD) and `Combined_Group` (CAD / No CAD). |
| `deconv` | The script's own `deconv_coefficients` reshaped to long format, scaled to percentages and merged with `cfdna_clinical`: one row per sample per cell type, columns `Cells`, `Proportion`, plus the clinical grouping columns. That reshaping step is not in the script. |
| `betas_FAM101A_region.RDS` | File read by the script; targeted betas for the 12 CpGs of the FAM101A region. |

### Figure 4

| Object | Contents |
| --- | --- |
| `array_beta_cg12633739`, `array_beta_cg24060527`, `array_beta_cg10604646` | Long-format microarray betas with columns `Cell` and `Methylation`. |
| `pbmc_cells`, `plaque_cells`, `heart_cells` | Character vectors naming which `Cell` entries belong to each tissue group (PBMCs n=3, myocardium n=3, plaques n=16). |
| `ddpcr_tissue_cg12633739`, `ddpcr_tissue_cg24060527`, `ddpcr_tissue_cg10604646` | ddPCR results in tissue, columns `Tissue` and `Methylation` (the unmethylated fraction). |
| `ddpcr_cells_cg12633739`, `ddpcr_cells_cg24060527`, `ddpcr_cells_cg10604646` | ddPCR results in plaque myofibroblasts (n=3) and plaque ECs (n=3). |

### Figure 5

| Object | Contents |
| --- | --- |
| `ddpcr_plasma_cg10604646` | Plasma ddPCR table; `Unmethylation_CpG3_cfdna` = unmethylated fraction × cfDNA concentration (ng/ml plasma). |
| `ddpcr_plasma_combined` | Plasma ddPCR table (n=322); `Mean_3CpGs_cfdna` = mean across the three CpGs, likewise in ng/ml plasma. |

## Data availability

Transcriptomics, epigenetics and single-cell RNA-seq data are available at DataverseNL:

- <https://doi.org/10.34894/4IKE3T>
- <https://doi.org/10.34894/TYHGEF>
- <https://doi.org/10.34894/D1MDKL>

## Dependencies

Analyses in the paper were run under R 3.6.2 (plaque methylation, bulk and
single-cell RNA-seq) and R 4.0.5 (cfDNA analyses), with Seurat 3.2.2.

```r
# CRAN
install.packages(c("dplyr", "tidyr", "stringr", "reshape2", "ggplot2", "ggpubr",
                   "scales", "pheatmap", "RColorBrewer", "randomForest", "pROC",
                   "caret", "Seurat", "nnls"))

# Bioconductor
BiocManager::install(c("limma", "DESeq2", "clusterProfiler", "org.Hs.eg.db"))
```
