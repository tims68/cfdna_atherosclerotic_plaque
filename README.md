# Atherosclerotic plaque-derived cell-free DNA is detectable in the circulation and elevated in patients with coronary artery disease

Analysis code for the main figures.

This study identifies a DNA methylation signature
specific to human atherosclerotic plaque and asks whether it can be detected in
cell-free DNA (cfDNA) in the plasma of patients with suspected CAD.

The analysis is split by data type and run in order. Panels A of Figures 1, 2,
4 and 5 are schematics and have no code.

| File | Contents |
| --- | --- |
| [`00_shared.R`](00_shared.R) | Libraries, constants and the helper functions the other three use. |
| [`01_plaque_tissue.R`](01_plaque_tissue.R) | Athero-Express plaque tissue: the methylation signature and its cell of origin. |
| [`02_cfdna_wgms.R`](02_cfdna_wgms.R) | Plasma cfDNA by whole-genome methylation sequencing. |
| [`03_cfdna_ddpcr.R`](03_cfdna_ddpcr.R) | The three lead CpGs by ddPCR, in tissue and in plasma. |

Upstream of all of them,
[`cfdna_wgems_processing.py`](cfdna_wgems_processing.py) takes the plasma cfDNA
sequencing from raw reads to methylation calls.

Each figure's section opens with the processing that produced its inputs: how
the reference atlas was built from raw IDATs, how the cfDNA methylomes were
reduced and imputed, how the ddPCR sheets became the plotted values, and how
each analysis cohort was derived. Those parts read raw data that is not
distributed here, so they document the method rather than run end to end.

The three numbered scripts build on each other, so run them in order after
`00_shared.R`.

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
Figure 3 opens by assembling the deconvolution atlas, the top 63 most
specifically *hypo*methylated CpGs for each sorted reference cell type, with the
63-CpG plaque signature standing in for plaque, and then running the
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
- **4B-D** Microarray methylation of the three lead CpGs in PBMCs, heart and plaque.
- **4E-G** The same three CpGs measured by ddPCR.
- **4H-J** ddPCR in plaque-derived SMC-like myofibroblasts vs plaque endothelial cells.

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
| `atlas_data_dir` | Directory holding the raw Moss et al. IDATs and the two platform sample sheets (`Sample_Sheet_GPL21145.csv`, `Sample_Sheet_GPL13534.csv`). Each sheet needs a `Sample_type` column. |
| `cross_reactive_probes` | TargetIDs from the Illumina 450K cross-reactive probe list. |
| `non_overlapping_cpgs` | CpG ids that do not behave equivalently between the 450K and EPIC platforms; dropped so the two can be merged. |
| `mset_plaque` | Normalised, filtered `GenomicRatioSet` for the Athero-Express plaques, with `Sample_Type` on the colData. |
| `atlas_raw` | **Built by the script** from the four objects above: one row per CpG; column `cpgs` plus one column per reference cell type and a `Plaques` column (mean beta over the 464 discovery plaques). |
| `atlas_beta_samples` | **Built by the script**: CpGs × individual samples (not averaged), column names like `Plaques_1`, `Monocytes_3`. |
| `gse50192_betas`, `gse50192_tissue` | Supplemental Figure 2A. Beta matrix and matching tissue labels for GSE50192: 17 somatic tissues from four autopsy donors on the 450K array, including coronary artery, thoracic and abdominal aorta and splenic artery. CpG ids as row names. |
| `plaque_betas_discovery`, `plaque_betas_replication` | Supplemental Figure 2. Signature CpGs × samples for the two Athero-Express cohorts, with `STUDY_NUMBER` as column names. |
| `plaque_clinical` | Supplemental Figure 2B. Athero-Express clinical table keyed on `STUDY_NUMBER`, carrying `Plaque_phenotype` (Fibrous / Fibroatheromatous / Atheromatous). |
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
| `plaque_sc_endmt` | Seurat object, the endothelial-to-mesenchymal transition subset of the same cells, with identities `SMC1`-`SMC4` and `EC1`-`EC4`. Used only by Supplemental Figure 3. |

### Figure 3

| Object | Contents |
| --- | --- |
| `deconv_atlas_raw` | Reference methylation atlas used for deconvolution: column `cpgs` plus one column per sorted cell type and a `Plaques` column. |
| `deconv_atlas_betas` | The same atlas as a CpGs × cell type matrix with CpG ids as row names, used to pick the CpGs the cfDNA methylomes are reduced to. |
| `cfdna_betas_raw` | CpGs × samples matrix of plasma cfDNA methylation **before** imputation, as percentages (0-100), with CpG ids as row names, assembled from the methylation calls of [`cfdna_wgems_processing.py`](cfdna_wgems_processing.py). The script converts it once to the 0-1 beta scale used everywhere else, reduces it to the 6,667 CpGs shared with the atlas, and imputes the gaps; roughly 8% of that matrix is missing. |
| `cfdna_clinical` | Clinical table for the UCORBIO whole-genome methylation cohort (n=52), in the same column order as `cfdna_betas_raw`, including `STUDY_NUMBER`, `Sex`, `Indication`, `CRP`, `cfDNA.(ng/ml.plasma)` and `Conclusion` (No CAD / 1-vessel CAD / 3-vessel CAD). |
| `betas_FAM101A_region.RDS` | File read by the script; targeted betas for the 12 CpGs of the FAM101A region. |

`cfdna_betas` and `deconv` are **built by the script**: `cfdna_betas` is the
reduced, imputed methylome matrix, and `deconv` is `deconv_coefficients`
reshaped to one row per sample per cell type and merged with the clinical
table. `Combined_Group` is derived from `Conclusion` rather than read in.

### Figure 4

| Object | Contents |
| --- | --- |
| `ddpcr_tissue_files` | Named list of paths to the three ddPCR tissue spreadsheets, keyed by CpG id. Each sheet's first two columns are the tissue label and the methylation percentage. |

Each set of panels is built from its own source:

- **4B-D** read the three CpGs out of `atlas_beta`, the Figure 1 atlas;
  `pbmcs`, `heart` and `plaques` name which atlas columns belong to each group.
- **4E-G** read whole-tissue ddPCR from `ddpcr_tissue_files`.
- **4H-J** read the sorted plaque cell populations from the same sheets.

The cg12633739 sheet stores the *methylated* percentage while the other two
store the unmethylated percentage, so that one is inverted rather than rescaled.

### Figure 5

| Object | Contents |
| --- | --- |
| `ddpcr_plasma_files` | Named list of paths to the three plasma ddPCR sheets, keyed by CpG id. Each carries `STUDY_NUMBER` and that CpG's unmethylated percentage (`Unmethylation_CpG1`, `_CpG2`, `_CpG3`). |
| `ucorbio_clinical` | UCORBIO clinical and laboratory table, keyed on `STUDY_NUMBER`, including `cfDNA (ng/ml.plasma)`, `CRP`, `Conclusion` and `Combined_Group`. |

`ddpcr_plasma_cg10604646` and `ddpcr_plasma_combined` are **built by the
script** from those two inputs. Study numbers are harmonised to the U-prefixed
form first. The prefix is restored rather than stripped, because a stripped
number is ambiguous (`82` and `U00082` are different patients). Merging the
assayed samples against the clinical table gives n=322; cg10604646 has a call
in 284 of those. `Unmethylation_CpG3_cfdna` and `Mean_3CpGs_cfdna` are the
unmethylated fraction scaled by each sample's own cfDNA concentration, giving
ng/ml plasma, with the scaling applied per CpG before averaging.

## cfDNA sequencing pipeline

[`cfdna_wgems_processing.py`](cfdna_wgems_processing.py) produces the
methylation calls that `cfdna_betas_raw` is assembled from. It submits one
SLURM job per step per sample, each depending on the last, and skips any step
whose output already exists so an interrupted run can be resumed.

Per sample: merge the per-lane FASTQs, FastQC, adapter- and quality-trim with
`trim_galore` (paired, phred33), align with `bismark` (bowtie2, `-N 0 -L 20`),
deduplicate with `samblaster -r` and coordinate-sort with `samtools`, re-sort by
read name, then call methylation with `bismark_methylation_extractor`
(`--comprehensive --merge_non_CpG --bedGraph --cytosine_report`). M-bias plots
are produced alongside, and the first 4 bases of read 1 plus the first 15 and
last 3 of read 2 are ignored when calling (`--ignore 4 --ignore_r2 15
--ignore_3prime_r2 3`) to drop the biased ends those plots reveal.

Run it as `python cfdna_wgems_processing.py -j config.json`, where the JSON
gives `working_directory`, `sample_file`, `data_directory`,
`samtools_directory` and `samblaster_directory`. The working directory must
contain a `genome` folder holding the bisulfite-converted reference. The sample
sheet is tab-separated with one row per sample: a `sample` column, an `n_fq`
count, and `fq_<n>_F` / `fq_<n>_R` columns naming each pair of raw files.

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
                   "scales", "pheatmap", "RColorBrewer", "openxlsx",
                   "randomForest", "pROC", "caret", "Seurat", "nnls", "mice"))

# Bioconductor
BiocManager::install(c("limma", "DESeq2", "clusterProfiler", "org.Hs.eg.db",
                       "minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19"))
```
