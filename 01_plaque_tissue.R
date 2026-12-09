# ==============================================================================
#  Plaque tissue: the methylation signature and its cell of origin
# ==============================================================================
#
#  Run after 00_shared.R and the files numbered before this one.
#
# ==============================================================================

source("00_shared.R")


# ==============================================================================
#  FIGURE 1
#  A plaque-specific methylation signature and its validation
# ==============================================================================

# ------------------------------------------------------------------------------
#  Building the reference atlas  (produces `atlas_raw`)
# ------------------------------------------------------------------------------
#
#  The reference atlas is built from the raw IDATs published by Moss et al.,
#  which span two Illumina platforms: the EPIC array (GPL21145) and the 450K
#  array (GPL13534). Sample origins and accessions are listed in the Methods.
#  Carotid plaque methylation from Athero-Express is added as one further
#  sample group, so plaque is treated like any other cell type.


# Each platform is read from its own sample sheet. Only primary tissue and
# sorted cell populations are kept.
read_platform <- function(data_dir, sample_sheet) {
  targets <- read.metharray.sheet(data_dir, pattern = sample_sheet)
  rgset   <- read.metharray.exp(targets = targets, force = TRUE)
  rgset[, !grepl("^(cfDNA|In vitro)", rgset$Sample_type)]
}

rgset_epic <- read_platform(atlas_data_dir, "Sample_Sheet_GPL21145.csv")
rgset_450k <- read_platform(atlas_data_dir, "Sample_Sheet_GPL13534.csv")


#' Normalise one platform and drop unreliable probes
#'
#' Functional normalisation, using sex predicted from the array itself since
#' the atlas pools both sexes. Five probe filters follow, in this order:
#' probes that failed detection in any sample, sex chromosomes (the atlas
#' mixes sexes), probes with a SNP at the CpG site, the Illumina
#' cross-reactive probe list, and probes that do not behave equivalently
#' between the 450K and EPIC platforms - the last one is what makes the two
#' platforms comparable.
#'
#' @param rgset              RGChannelSet for one platform.
#' @param cross_reactive     TargetIDs of the cross-reactive probes.
#' @param non_overlapping    CpG ids that differ between 450K and EPIC.
#' @return GenomicRatioSet, filtered.
normalise_and_filter <- function(rgset, cross_reactive, non_overlapping) {
  predicted_sex <- getSex(mapToGenome(rgset), cutoff = -2)$predictedSex
  mset <- preprocessFunnorm(rgset, sex = ifelse(predicted_sex == "M", "Male", "Female"))

  detection <- detectionP(rgset)[featureNames(mset), ]
  mset <- mset[rowSums(detection < 0.01) == ncol(mset), ]

  annotation <- getAnnotation(mset)
  sex_probes <- annotation$Name[annotation$chr %in% c("chrX", "chrY")]
  mset <- mset[!featureNames(mset) %in% sex_probes, ]

  mset <- dropLociWithSnps(mset)
  mset <- mset[!featureNames(mset) %in% cross_reactive, ]
  mset[!featureNames(mset) %in% non_overlapping, ]
}

mset_epic <- normalise_and_filter(rgset_epic, cross_reactive_probes, non_overlapping_cpgs)
mset_450k <- normalise_and_filter(rgset_450k, cross_reactive_probes, non_overlapping_cpgs)


# Merge the platforms on CpG id and append the plaque samples. Column names are
# sample types, so a cell type measured n times appears as n columns.
beta_by_sample <- function(mset, sample_types) {
  betas <- as.data.frame(getBeta(mset))
  colnames(betas) <- sample_types
  betas$cpgs <- rownames(betas)
  betas
}

atlas_samples <- Reduce(
  function(x, y) merge(x, y, by = "cpgs"),
  list(beta_by_sample(mset_epic, mset_epic$Sample_type),
       beta_by_sample(mset_450k, mset_450k$Sample_type),
       beta_by_sample(mset_plaque, sub("plaque", "Plaque", mset_plaque$Sample_Type))))

rownames(atlas_samples) <- atlas_samples$cpgs
atlas_samples <- dplyr::select(atlas_samples, -cpgs)

# `atlas_beta_samples` keeps the individual samples; Figure 1C uses it to train
# the classifier, and names its columns <cell type>_<replicate>.
atlas_beta_samples <- atlas_samples
colnames(atlas_beta_samples) <- make.unique(colnames(atlas_samples), sep = "_")


# Average the replicate samples of each cell type into one column per type.

atlas_cell_types <- list(
  Ileum_fibroblasts        = "Ileum.*fibro",
  Neutrophils              = "Neu",
  NK_cells                 = "NK",
  B_cells                  = "Bcell|B cell",
  CD4T_cells               = "CD4T",
  CD8T_cells               = "CD8T",
  Monocytes                = "Mono",
  Vascular_ECs             = "Vascular e",
  Pancreatic_beta_cells    = "Pancreatic b",
  Lung_epithelial_cells    = "Lung e",
  Hepatocytes              = "Hepa",
  Pancreatic_duct_cells    = "Pancreatic d",
  Pancreatic_acinar_cells  = "Pancreatic a",
  Cortical_neurons         = "Cortical n",
  Colon_epithelial_cells   = "Colon e",
  Keratinocytes            = "Kerat",
  Left_atrium              = "Left A",
  Erythrocyte_progenitors  = "MEP",
  Chondrocytes             = "Chondro",
  Dermal_fibroblasts       = "Dermal f",
  Mammary_fibroblasts      = "Mammary f",
  Mammary_epithelial_cells = "Mammary epi",
  Mammary_ECs              = "Mammary endo",
  Left_ventricle           = "Left ventricle$",
  Left_ventricle_ischemic  = "ischemic\\)",
  Vascular_SMCs            = "Vascular SMC",
  Vascular_plaque_SMCs     = "Vascular pl",
  Adipocytes               = "Adipo",
  Plaques                  = "^Plaque"
)

atlas_raw <- sapply(atlas_cell_types, function(pattern) {
  rowMeans(atlas_samples[, grep(pattern, colnames(atlas_samples)), drop = FALSE],
           na.rm = TRUE)
})
atlas_raw <- data.frame(cpgs = rownames(atlas_samples), atlas_raw,
                        check.names = FALSE)
rownames(atlas_raw) <- rownames(atlas_samples)


# ------------------------------------------------------------------------------
#  Figure 1B - methylation atlas of 27 cell types plus plaque
# ------------------------------------------------------------------------------

# Keep the 26 reference cell types used in the paper plus plaque, and switch the
# underscores in the column names to spaces so they print nicely on the figures.
atlas_beta_cpgs <- atlas_raw %>%
  dplyr::select(cpgs,
                Monocytes, Neutrophils, B_cells, NK_cells, CD8T_cells, CD4T_cells,
                Erythrocyte_progenitors, Lung_epithelial_cells,
                Pancreatic_acinar_cells, Pancreatic_beta_cells, Pancreatic_duct_cells,
                Colon_epithelial_cells, Keratinocytes, Mammary_epithelial_cells,
                Hepatocytes, Dermal_fibroblasts, Mammary_fibroblasts,
                Ileum_fibroblasts, Chondrocytes, Cortical_neurons, Adipocytes,
                Vascular_ECs, Mammary_ECs, Left_atrium, Left_ventricle,
                Vascular_SMCs, Plaques) %>%
  rename_all(~ str_replace_all(., "_", " "))

atlas_beta <- atlas_beta_cpgs[, -1]

# Top 100 specifically unmethylated CpGs per cell type. Overlap between cell
# types brings 27 x 100 = 2,700 down to 2,475 unique CpGs.
hypo_result  <- top_hypomethylated_cpgs(atlas_beta_cpgs, n_per_type = 100)
hypo_by_type <- hypo_result$per_type
atlas_cpgs_hypo <- unique(hypo_result$all)

atlas_heatmap <- atlas_beta_cpgs %>%
  filter(cpgs %in% atlas_cpgs_hypo) %>%
  arrange(match(cpgs, atlas_cpgs_hypo)) %>%
  dplyr::select(-cpgs)

legend_breaks <- seq(0, 1, by = 0.2)
legend_labels <- paste0(legend_breaks * 100, "%")

pheatmap(1 - atlas_heatmap,
         cluster_rows = FALSE, cluster_cols = FALSE,
         show_rownames = FALSE, annotation_names_row = FALSE,
         angle_col = 45, fontsize = 13, fontsize_col = 13,
         color = colorRampPalette(rev(brewer.pal(9, "PuBu")))(100)[80:5],
         legend_breaks = legend_breaks, legend_labels = legend_labels,
         width = 10, height = 10)


# ------------------------------------------------------------------------------
#  Figure 1C - how many CpGs are needed to predict sample origin
# ------------------------------------------------------------------------------

# Start from the 100 most plaque-specific CpGs and add them one at a time,
# scoring a random forest each time, to find where the AUC plateaus.
plaque_cpgs <- hypo_by_type$Plaques

# Plaque contributes many more samples than any reference cell type, so it is
# downsampled to 20 to keep the classifier balanced.
plaque_samples      <- grep("^Plaques", colnames(atlas_beta_samples), value = TRUE)
downsampled_plaques <- sample(plaque_samples, 20)
selected_samples    <- c(setdiff(colnames(atlas_beta_samples), plaque_samples),
                         downsampled_plaques)

balanced_data <- atlas_beta_samples[plaque_cpgs, selected_samples]

# Sample labels are the column names with the trailing replicate number removed.
cell_types    <- gsub("_\\d+$", "", colnames(balanced_data))
balanced_data <- as.data.frame(t(balanced_data))
balanced_data$label <- as.factor(cell_types)

train_index <- createDataPartition(balanced_data$label, p = 0.7, list = FALSE, times = 1)
train_data  <- balanced_data[train_index, ]
test_data   <- balanced_data[-train_index, ]

train_labels <- train_data$label
test_labels  <- test_data$label
train_data   <- train_data[, colnames(train_data) != "label"]
test_data    <- test_data[,  colnames(test_data)  != "label"]

auc_results <- sapply(seq_along(colnames(train_data)), function(i) {
  rf_model    <- randomForest(train_data[, 1:i, drop = FALSE], train_labels,
                              ntree = 500, importance = TRUE)
  predictions <- predict(rf_model, test_data[, 1:i, drop = FALSE], type = "prob")
  multiclass.roc(test_labels, predictions)$auc   # one-vs-rest multi-class AUC
})

auc_df <- data.frame(CpG_Count = seq_along(auc_results), AUC = auc_results)
optimal_cpgs <- which.max(auc_df$AUC)

fig1c <- ggplot(auc_df, aes(x = CpG_Count, y = AUC)) +
  geom_line(color = "blue") +
  geom_vline(xintercept = optimal_cpgs, linetype = "dashed", color = "black") +
  annotate("text", x = 85, y = 0.85, label = paste(optimal_cpgs, "CpGs"),
           vjust = -1, color = "black", size = 4) +
  labs(title = "Cell type prediction", x = "Number of CpGs Included", y = "AUC") +
  theme_paper +
  theme(plot.title = element_text(size = 13, hjust = 0.5))

# The AUC plateaus at 63 CpGs; that set is the plaque signature used from here on.
plaque_signature_63 <- hypo_by_type$Plaques[1:63]


# ------------------------------------------------------------------------------
#  Figure 1D - internal validation (Athero-Express replication set, n=190)
# ------------------------------------------------------------------------------

validation_carotid_ae <- validate_signature(atlas_carotid_ae, plaque_signature_63)

fig1d <- plot_validation(validation_carotid_ae,
                         panel_title  = "Carotid AE Validation",
                         x_label_all  = -0.8,
                         label_size   = 4.5)


# ------------------------------------------------------------------------------
#  Figure 1E - external validation in three published plaque datasets
# ------------------------------------------------------------------------------

validation_carotid_val  <- validate_signature(atlas_carotid_val,  plaque_signature_63)
validation_aortic_adv   <- validate_signature(atlas_aortic_adv,   plaque_signature_63)
validation_aortic_early <- validate_signature(atlas_aortic_early, plaque_signature_63)

fig1e_carotid <- plot_validation(validation_carotid_val,
                                 panel_title   = "Carotid validation",
                                 x_label_hypo  = -2.5)

fig1e_aortic_advanced <- plot_validation(validation_aortic_adv,
                                         panel_title = "Aortic advanced validation")

fig1e_aortic_early <- plot_validation(validation_aortic_early,
                                      panel_title  = "Aortic early validation",
                                      x_label_all  = -0.7)


# ------------------------------------------------------------------------------
#  Figure 1F - the signature across all plaque datasets and all cell types
# ------------------------------------------------------------------------------

# Restrict every dataset to the CpGs measured in all of them, then pull the
# plaque column out of each one and add it to the atlas as its own "cell type".
common_cpgs <- Reduce(intersect, list(
  rownames(atlas_beta),
  rownames(betas_carotid_ae),
  rownames(betas_carotid_val),
  rownames(betas_aortic_adv),
  rownames(betas_aortic_early)
))

atlas_common <- atlas_beta[match(common_cpgs, rownames(atlas_beta)), ]

atlas_common$Carotid_plaques            <- atlas_common$Plaques
atlas_common$Carotid_AE_validation      <- betas_carotid_ae[match(common_cpgs, rownames(betas_carotid_ae)), ]$Plaque
atlas_common$Carotid_validation         <- betas_carotid_val[match(common_cpgs, rownames(betas_carotid_val)), ]$Plaque
atlas_common$Aortic_advanced_validation <- betas_aortic_adv[match(common_cpgs, rownames(betas_aortic_adv)), ]$Plaque
atlas_common$Aortic_early_validation    <- betas_aortic_early[match(common_cpgs, rownames(betas_aortic_early)), ]$Plaque

signature_across_datasets <- atlas_common %>%
  dplyr::select(Carotid_plaques, Carotid_AE_validation, Carotid_validation,
                Aortic_advanced_validation, Aortic_early_validation,
                Monocytes, Neutrophils, "B cells", "NK cells", "CD8T cells",
                "CD4T cells", "Erythrocyte progenitors", "Lung epithelial cells",
                "Pancreatic acinar cells", "Pancreatic beta cells",
                "Pancreatic duct cells", "Colon epithelial cells", "Keratinocytes",
                "Mammary epithelial cells", Hepatocytes, "Dermal fibroblasts",
                "Mammary fibroblasts", "Ileum fibroblasts", Chondrocytes,
                "Cortical neurons", Adipocytes, "Vascular ECs", "Mammary ECs",
                "Left atrium", "Left ventricle", "Vascular SMCs") %>%
  rename_all(~ str_replace_all(., "_", " "))

signature_across_datasets <- signature_across_datasets %>%
  filter(rownames(.) %in% plaque_signature_63) %>%
  arrange(match(rownames(.), plaque_signature_63))

signature_across_datasets$cpgs <- rownames(signature_across_datasets)

signature_long <- melt(signature_across_datasets, id.vars = "cpgs",
                       variable.name = "Cell", value.name = "Methylation")

plaque_datasets <- c("Carotid plaques", "Carotid AE validation", "Carotid validation",
                     "Aortic advanced validation", "Aortic early validation")

signature_long <- signature_long %>%
  mutate(Group = factor(ifelse(Cell %in% plaque_datasets, "Plaques", "Cell types"),
                        levels = c("Plaques", "Cell types")))

# Mean unmethylation reported in the abstract: ~39% in plaque vs ~7% elsewhere.
is_plaque <- signature_long$Cell %in% plaque_datasets
mean_unmethylation_plaque     <- 1 - mean(signature_long$Methylation[is_plaque],  na.rm = TRUE)
mean_unmethylation_cell_types <- 1 - mean(signature_long$Methylation[!is_plaque], na.rm = TRUE)

signature_plaque_vs_other <- t.test(signature_long$Methylation[is_plaque],
                                    signature_long$Methylation[!is_plaque])

fig1f <- ggplot(signature_long, aes(x = Cell, y = 1 - Methylation, fill = Group)) +
  geom_boxplot(na.rm = TRUE) +
  labs(x = NULL, y = "Proportion of unmethylated fragments",
       title = "Plaque signature (63 CpGs)") +
  theme_paper +
  theme(axis.text.x = element_text(size = 13, angle = 45, hjust = 1)) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(labels = percent_format(scale = 100)) +
  scale_fill_manual(values = c("Plaques" = "red", "Cell types" = "steelblue")) +
  annotate("text", x = 10, y = 0.85,
           label = format_p(signature_plaque_vs_other$p.value), size = 4.5)



#  The signature was selected in the discovery cohort. This panel asks how high
#  those same CpGs rank when each validation dataset is ranked on its own: if
#  the signature is real, its CpGs should sit near the top of every dataset's
#  own list of plaque-specific marks. Shown over the top 200 per dataset.

#' Rank the plaque column of one dataset and mark the signature CpGs
#'
#' @param atlas    CpGs x cell type matrix with a "Plaques" column, where that
#'                 column holds the dataset being ranked.
#' @param n_top    how many of that dataset's top CpGs to show.
#' @param label    dataset name for the y axis.

plaque_rank_table <- function(atlas, n_top, label) {
  ranked <- top_hypomethylated_cpgs(
    data.frame(cpgs = rownames(atlas), atlas, check.names = FALSE),
    n_per_type = n_top)

  cpgs <- ranked$per_type$Plaques[seq_len(n_top)]

  data.frame(Dataset = label,
             Rank    = seq_len(n_top),
             CpG     = cpgs,
             Highlight = factor(
               ifelse(cpgs %in% plaque_signature_63,
                      "Plaque methylation signature", "Other"),
               levels = c("Plaque methylation signature", "Other")))
}

rank_datasets <- list("Carotid AE validation"      = atlas_carotid_ae,
                      "Carotid validation"         = atlas_carotid_val,
                      "Aortic advanced validation" = atlas_aortic_adv,
                      "Aortic early validation"    = atlas_aortic_early)

# --- Suppl 1B: reproducibility of plaque methylation signature ---

plot_signature_ranks <- function(n_top) {
  ranks <- bind_rows(lapply(names(rank_datasets), function(label) {
    plaque_rank_table(rank_datasets[[label]], n_top, label)
  }))
  ranks$Dataset <- factor(ranks$Dataset, levels = rev(names(rank_datasets)))

  ggplot(ranks, aes(x = Rank, y = Dataset, fill = Highlight)) +
    geom_tile(color = "grey", height = 0.8) +
    scale_fill_manual(values = c("Plaque methylation signature" = "red",
                                 "Other" = "grey80")) +
    labs(x = paste("Top", n_top, "CpGs per plaque dataset"), y = NULL, title = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 13),
          axis.text.y = element_text(size = 13),
          axis.title.x = element_text(size = 13),
          legend.title = element_blank(),
          legend.text = element_text(size = 13),
          legend.position = "top")
}

suppl_fig1b <- plot_signature_ranks(200)

# Percentage of the 63 signature CpGs recovered in each dataset's own top 200.
signature_recovery <- bind_rows(lapply(names(rank_datasets), function(label) {
  plaque_rank_table(rank_datasets[[label]], 200, label)
})) %>%
  group_by(Dataset) %>%
  summarise(Recovered_pct = 100 * sum(CpG %in% plaque_signature_63) / 63,
            .groups = "drop")




#' Mean unmethylated fraction over a set of CpGs, per sample
signature_score <- function(betas, cpgs, label, group) {
  shared <- intersect(cpgs, rownames(betas))
  data.frame(sample = colnames(betas),
             tissue = label,
             group  = group,
             signature    = colMeans(1 - betas[shared, , drop = FALSE], na.rm = TRUE),
             ddPCR_mean_3 = colMeans(1 - betas[intersect(c(CPG1, CPG2, CPG3), shared), ,
                                               drop = FALSE], na.rm = TRUE),
             row.names = NULL)
}


# --- Suppl 2A: plaque signature in plaque, healthy artery and vascular cells ---

healthy_artery_tissues <- c("Coronary_artery", "Aorta_thoracic",
                            "Aorta_abdominal", "Splenic_artery")

# CpGs measurable in every dataset: 60 of the 63.
shared_signature_cpgs <- Reduce(intersect, list(plaque_signature_63,
                                                rownames(gse50192_betas),
                                                rownames(plaque_betas_discovery),
                                                rownames(atlas_beta)))

artery_betas <- gse50192_betas[, gse50192_tissue %in% healthy_artery_tissues, drop = FALSE]

# Cultured vascular endothelial and smooth muscle cells from the Figure 1 atlas.
vascular_cell_betas <- as.matrix(atlas_beta[, c("Vascular ECs", "Vascular SMCs")])

vascular_scores <- bind_rows(
  signature_score(plaque_betas_discovery,  shared_signature_cpgs,
                  "Carotid plaque (discovery)",   "Plaque"),
  signature_score(plaque_betas_replication, shared_signature_cpgs,
                  "Carotid plaque (replication)", "Plaque"),
  signature_score(artery_betas, shared_signature_cpgs,
                  "Healthy artery", "Healthy artery"),
  signature_score(vascular_cell_betas, shared_signature_cpgs,
                  "Normal vascular cells", "Normal vascular cells"))

vascular_scores$group <- factor(vascular_scores$group,
                                levels = c("Plaque", "Healthy artery",
                                           "Normal vascular cells"))

suppl_fig2a <- vascular_scores %>%
  pivot_longer(c(signature, ddPCR_mean_3), names_to = "Score", values_to = "Unmethylation") %>%
  mutate(Score = factor(Score, levels = c("signature", "ddPCR_mean_3"),
                        labels = c(paste0("Plaque signature (", length(shared_signature_cpgs), " CpGs)"),
                                   "Mean of the three ddPCR CpGs"))) %>%
  ggplot(aes(x = tissue, y = Unmethylation, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
  facet_wrap(~ Score, ncol = 1, scales = "free_y") +
  scale_y_continuous(labels = percent_format(scale = 100)) +
  scale_fill_manual(values = c("Plaque" = "red",
                               "Healthy artery" = "steelblue",
                               "Normal vascular cells" = "grey70"), name = NULL) +
  labs(x = NULL, y = "Proportion of unmethylated fragments") +
  theme_paper +
  theme(axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
        legend.position = "top")


# --- Suppl 2B: plaque signature across plaque phenotypes ---

phenotype_levels <- c("Fibrous", "Fibroatheromatous", "Atheromatous")

phenotype_scores <- bind_rows(
  signature_score(plaque_betas_discovery,  plaque_signature_63,
                  "Discovery (n=464)",   "Plaque"),
  signature_score(plaque_betas_replication, plaque_signature_63,
                  "Replication (n=190)", "Plaque")) %>%
  rename(STUDY_NUMBER = sample, cohort = tissue) %>%
  inner_join(plaque_clinical %>%
               mutate(STUDY_NUMBER = as.character(STUDY_NUMBER),
                      Plaque_phenotype = factor(Plaque_phenotype,
                                                levels = phenotype_levels)) %>%
               dplyr::select(STUDY_NUMBER, Plaque_phenotype),
             by = "STUDY_NUMBER") %>%
  filter(!is.na(Plaque_phenotype))

suppl_fig2b <- phenotype_scores %>%
  pivot_longer(c(signature, ddPCR_mean_3), names_to = "Score", values_to = "Unmethylation") %>%
  mutate(Score = factor(Score, levels = c("signature", "ddPCR_mean_3"),
                        labels = c("Plaque signature (63 CpGs)",
                                   "Mean of the three ddPCR CpGs"))) %>%
  ggplot(aes(x = Plaque_phenotype, y = Unmethylation, fill = Plaque_phenotype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.4) +
  facet_grid(Score ~ cohort, scales = "free_y") +
  scale_y_continuous(labels = percent_format(scale = 100)) +
  scale_fill_manual(values = col_cad_3group, guide = "none") +
  labs(x = NULL, y = "Proportion of unmethylated fragments") +
  theme_paper +
  theme(axis.text.x = element_text(size = 11, angle = 45, hjust = 1))




# ==============================================================================
#  FIGURE 2
#  Which plaque cell type does the signature come from?
# ==============================================================================

# ------------------------------------------------------------------------------
#  Figure 2B - signature CpGs in plaque and the vascular / blood cell types
# ------------------------------------------------------------------------------

signature_beta <- atlas_beta[rownames(atlas_beta) %in% plaque_signature_63, ]

signature_by_celltype <- signature_beta[signature_row_order,
  c("Plaques", "Vascular SMCs", "Vascular ECs", "Monocytes", "Neutrophils",
    "B cells", "CD8T cells", "NK cells", "Erythrocyte progenitors")]

colnames(signature_by_celltype) <- sub("Erythrocyte progenitors", "Ery progenitors",
                                       colnames(signature_by_celltype))

legend_breaks <- seq(0, 1, by = 0.1)
legend_labels <- paste0(legend_breaks * 100, "%")

# Three row clusters: CpGs unmethylated mainly in SMCs, mainly in ECs, or in both.
pheatmap(1 - signature_by_celltype,
         cluster_rows = TRUE, cluster_cols = FALSE, cutree_rows = 3,
         show_rownames = FALSE, annotation_names_row = FALSE,
         angle_col = 45, fontsize = 13, fontsize_col = 13,
         color = colorRampPalette(rev(brewer.pal(9, "PuBu")))(100)[80:5],
         legend_breaks = legend_breaks, legend_labels = legend_labels,
         width = 10, height = 10)


# ------------------------------------------------------------------------------
#  Figure 2C - the 12 SMC-linked signature CpGs
# ------------------------------------------------------------------------------

#' Signature CpGs specifically hypomethylated in one plaque cell type
#'
#' limma contrast of the target cell type against all the others, keeping CpGs
#' where the target is at least `min_difference` less methylated than the
#' average of the rest. Applied to vascular SMCs this returns the 12 CpGs of
#' Figure 2C; the same call with "Vascular ECs" gives the 12 EC-specific CpGs
#' used in the supplemental figures.
cell_type_specific_cpgs <- function(betas, cell_type,
                                    min_difference = 0.15, max_padj = 0.05) {
  group  <- ifelse(colnames(betas) == cell_type, "target", "other")
  design <- model.matrix(~ 0 + factor(group))
  colnames(design) <- levels(factor(group))

  fit <- lmFit(betas, design)
  fit <- contrasts.fit(fit, makeContrasts(target - other, levels = design))
  fit <- eBayes(fit)

  results <- topTable(fit, adjust.method = "fdr", sort.by = "P", number = Inf)

  # Absolute methylation gap, which the moderated t-statistic on its own does
  # not capture: target cell type vs the mean of the remaining cell types.
  other_cells <- setdiff(colnames(betas), cell_type)
  difference  <- betas[rownames(results), cell_type] -
                 rowMeans(betas[rownames(results), other_cells])

  rownames(results)[difference < -min_difference & results$adj.P.Val < max_padj]
}

# The same eight cell types as Figure 2B, without the plaque column itself.
signature_cell_types <- signature_beta[
  , c("Vascular SMCs", "Vascular ECs", "Monocytes", "Neutrophils",
      "B cells", "CD8T cells", "NK cells", "Erythrocyte progenitors")]

smc_cpgs <- cell_type_specific_cpgs(signature_cell_types, "Vascular SMCs")

smc_signature_by_celltype <- signature_by_celltype[
  rownames(signature_by_celltype) %in% smc_cpgs,
  colnames(signature_by_celltype) != "Plaques"]

smc_signature_by_celltype$cpgs <- rownames(smc_signature_by_celltype)

smc_long <- melt(smc_signature_by_celltype, id.vars = "cpgs",
                 variable.name = "Cell", value.name = "Methylation")

smc_vs_other <- t.test(
  (1 - smc_long$Methylation)[smc_long$Cell == "Vascular SMCs"],
  (1 - smc_long$Methylation)[smc_long$Cell != "Vascular SMCs"])

smc_long <- smc_long %>%
  mutate(Group = factor(ifelse(Cell == "Vascular SMCs", "Vascular SMCs", "Cell types"),
                        levels = c("Vascular SMCs", "Cell types")))

fig2c <- ggplot(smc_long, aes(x = Cell, y = 1 - Methylation, fill = Group)) +
  geom_boxplot(na.rm = TRUE) +
  labs(x = NULL, y = "Proportion of unmethylated fragments",
       title = "SMC-specific plaque signature (12 CpGs)") +
  theme_paper +
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("Vascular SMCs" = "red", "Cell types" = "steelblue")) +
  coord_cartesian(ylim = c(0, 0.6)) +
  scale_y_continuous(labels = percent_format(scale = 100)) +
  annotate("text", x = 4.5, y = 0.55, label = format_p(smc_vs_other$p.value), size = 4.5) +
  guides(fill = "none")


# ------------------------------------------------------------------------------
#  Figure 2D - genes whose expression tracks methylation at the SMC CpGs
# ------------------------------------------------------------------------------

#' Differential expression against the methylation level of a single CpG

dge_by_cpg <- function(rna_counts, rna_meta, gene_meta, cpg) {
  dds <- DESeqDataSetFromMatrix(countData = rna_counts,
                                colData   = rna_meta,
                                design    = as.formula(paste("~", cpg)))
  dds <- DESeq(dds)

  res <- results(dds)
  res <- res[order(res$pvalue), ]
  res$SYMBOL <- gene_meta$SYMBOL[match(rownames(res), gene_meta$ensemble_id)]
  res$chr    <- gene_meta$chr[match(rownames(res), gene_meta$ensemble_id)]

  statistics <- as.data.frame(res) %>%
    filter(pvalue < 0.001 & log2FoldChange < -2) %>%
    dplyr::select(SYMBOL, chr, log2FoldChange, pvalue, padj)

  list(significant_genes = unique(statistics$SYMBOL), statistics = statistics)
}

smc_cpg_dge <- lapply(setNames(smc_cpgs, smc_cpgs), function(cpg) {
  dge_by_cpg(rna_counts, rna_meta, gene_meta, cpg)
})

# 98 unique genes across the 12 CpGs.
smc_cpg_genes <- unique(unlist(lapply(smc_cpg_dge, function(x) x$significant_genes)))

smc_cpg_go <- enrichGO(gene     = smc_cpg_genes,
                       OrgDb    = org.Hs.eg.db,
                       keyType  = "SYMBOL",
                       ont      = "ALL",
                       universe = unique(gene_meta$SYMBOL))

# Shortened so the term fits on the y axis.
smc_cpg_go@result$Description[
  smc_cpg_go@result$Description == "regulation of cellular response to growth factor stimulus"
] <- "cellular response to growth factor stimulus"

fig2d <- dotplot(smc_cpg_go, font.size = 12) +
  scale_colour_gradient(low = "orange", high = "purple") +
  scale_size(range = c(5, 10), breaks = seq(0, 16, 4)) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(axis.text.x  = element_text(size = 12),
        axis.text.y  = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text  = element_text(size = 13),
        title        = element_text(size = 14))


# ------------------------------------------------------------------------------
#  Figures 2E and 2F - single-cell plaque RNA-seq
# ------------------------------------------------------------------------------

#' Collapse Seurat cluster names into readable cell type labels
#'
#' Patterns are applied in order, so more specific patterns must come first
#' (for example CD79A before CD79, CD3+CD56+ before CD3+).
relabel_clusters <- function(idents, mapping) {
  labels <- as.character(idents)
  for (pattern in names(mapping)) labels[grep(pattern, labels)] <- mapping[[pattern]]
  labels
}

# Figure 2E groups all CD68+ clusters together; Figure 2F keeps them separate,
# so the two panels use slightly different label sets.
umap_labels <- c("KIT"                          = "Mast Cells",
                 "CD68\\+CD4\\+"                = "Monocytes",
                 "CD68\\+ABCA"                  = "CD68+ Macrophages",
                 "CD68\\+IL18"                  = "CD68+ Macrophages",
                 "CD68\\+CASP1"                 = "CD68+ Macrophages",
                 "CD68\\+CD1C"                  = "Dendritic Cells",
                 "ACTA2\\+"                     = "ACTA2+ SMCs",
                 "CD3\\+CD56\\+"                = "NK-Cells",
                 "CD34\\+ Endothelial Cells II" = "CD34+ ECs II",
                 "CD34\\+ Endothelial Cells I"  = "CD34+ ECs I",
                 "CD3\\+"                       = "T-Cells",
                 "FOXP3\\+"                     = "T-Cells",
                 "CD79A"                        = "Memory B-Cells",
                 "CD79"                         = "Plasma B-Cells")

violin_labels <- c("KIT"                          = "Mast Cells",
                   "CD68\\+CD4\\+"                = "Monocytes",
                   "CD68\\+ABCA"                  = "Foam Cells",
                   "CD68\\+IL18"                  = "Res Macrophages",
                   "CD68\\+CASP1"                 = "Inflam Macrophages",
                   "CD68\\+CD1C"                  = "Dendritic Cells",
                   "ACTA2\\+"                     = "SMCs",
                   "CD3\\+CD56\\+"                = "NK-Cells",
                   "CD34\\+ Endothelial Cells II" = "ECs II",
                   "CD34\\+ Endothelial Cells I"  = "ECs I",
                   "CD3\\+"                       = "T-Cells",
                   "FOXP3\\+"                     = "T-Cells",
                   "CD79A"                        = "Memory B-Cells",
                   "CD79"                         = "Plasma B-Cells")


# --- Figure 2E: UMAP of the plaque cell populations ---

plaque_sc$clusters_ct <- factor(
  relabel_clusters(plaque_sc@active.ident, umap_labels),
  levels = rev(c("Dendritic Cells", "Plasma B-Cells", "Mast Cells", "Monocytes",
                 "CD68+ Macrophages", "NK-Cells", "Memory B-Cells", "T-Cells",
                 "CD34+ ECs I", "CD34+ ECs II", "ACTA2+ SMCs")))

fig2e <- DimPlot(plaque_sc, label = TRUE, label.size = 4,
                 group.by = "clusters_ct", repel = TRUE) +
  labs(title = NULL, y = "UMAP_2", x = "UMAP_1", fill = NULL) +
  theme(axis.text.x     = element_text(size = 10),
        axis.text.y     = element_text(size = 10),
        axis.title.x    = element_text(size = 10),
        axis.title.y    = element_text(size = 10),
        legend.title    = element_text(size = 11),
        legend.text     = element_text(size = 10),
        title           = element_text(size = 12),
        legend.position = "none") +
  NoLegend()


# --- Figure 2F: expression of the SMC-linked genes per cell population ---

plaque_sc$clusters_ct <- factor(
  relabel_clusters(plaque_sc@active.ident, violin_labels),
  levels = c("SMCs", "ECs I", "ECs II", "Foam Cells", "Res Macrophages",
             "Inflam Macrophages", "Dendritic Cells", "Monocytes", "T-Cells",
             "NK-Cells", "Memory B-Cells", "Plasma B-Cells", "Mast Cells"))

plaque_sc_scored <- AddModuleScore(object   = plaque_sc,
                                   assay    = "RNA",
                                   features = list(smc_cpg_genes),
                                   ctrl     = 5,
                                   name     = "genes_cpg_")

fig2f <- VlnPlot(plaque_sc_scored, features = "genes_cpg_1",
                 group.by = "clusters_ct", pt.size = 0) +
  theme_classic(base_size = 14, base_family = "sans") +
  labs(title = NULL, y = "Module Score", x = NULL, fill = NULL) +
  theme(axis.text.x     = element_text(size = 11, angle = 45, hjust = 1),
        axis.text.y     = element_text(size = 13),
        axis.title.x    = element_text(size = 13),
        axis.title.y    = element_text(size = 13),
        legend.title    = element_text(size = 14),
        legend.text     = element_text(size = 13),
        plot.title      = element_text(size = 14, hjust = 0.5),
        legend.position = "none")


#  The Figure 2 analysis repeated for the EC-specific CpGs.

ec_cpgs <- cell_type_specific_cpgs(signature_cell_types, "Vascular ECs")

# --- Suppl 3A: the EC-specific signature CpGs across the plaque cell types ---

ec_signature_by_celltype <- signature_by_celltype[
  rownames(signature_by_celltype) %in% ec_cpgs,
  colnames(signature_by_celltype) != "Plaques"]

legend_breaks <- seq(0, 0.6, by = 0.1)
legend_labels <- paste0(legend_breaks * 100, "%")

pheatmap(1 - ec_signature_by_celltype,
         cluster_rows = TRUE, cluster_cols = FALSE,
         show_rownames = TRUE, annotation_names_row = FALSE,
         angle_col = 45, fontsize = 11, fontsize_col = 11,
         color = colorRampPalette(rev(brewer.pal(9, "PuBu")))(100)[80:5],
         legend_breaks = legend_breaks, legend_labels = legend_labels)

ec_signature_by_celltype$cpgs <- rownames(ec_signature_by_celltype)

ec_long <- melt(ec_signature_by_celltype, id.vars = "cpgs",
                variable.name = "Cell", value.name = "Methylation")

ec_vs_other <- t.test(
  (1 - ec_long$Methylation)[ec_long$Cell == "Vascular ECs"],
  (1 - ec_long$Methylation)[ec_long$Cell != "Vascular ECs"])

ec_long <- ec_long %>%
  mutate(Group = factor(ifelse(Cell == "Vascular ECs", "Vascular ECs", "Cell types"),
                        levels = c("Vascular ECs", "Cell types")))

suppl_fig3a <- ggplot(ec_long, aes(x = Cell, y = 1 - Methylation, fill = Group)) +
  geom_boxplot(na.rm = TRUE) +
  labs(x = NULL, y = "Proportion of unmethylated fragments",
       title = paste0("EC-specific plaque signature (", length(ec_cpgs), " CpGs)")) +
  theme_paper +
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("Vascular ECs" = "red", "Cell types" = "steelblue")) +
  coord_cartesian(ylim = c(0, 0.6)) +
  scale_y_continuous(labels = percent_format(scale = 100)) +
  annotate("text", x = 4.5, y = 0.55, label = format_p(ec_vs_other$p.value), size = 4.5) +
  guides(fill = "none")


# --- Suppl 3B: GO enrichment of the genes tracking the EC CpGs ---

ec_cpg_dge <- lapply(setNames(ec_cpgs, ec_cpgs), function(cpg) {
  dge_by_cpg(rna_counts, rna_meta, gene_meta, cpg)
})

# 294 unique genes across the EC CpGs, against 98 for the SMC CpGs.
ec_cpg_genes <- unique(unlist(lapply(ec_cpg_dge, function(x) x$significant_genes)))

ec_cpg_go <- enrichGO(gene     = ec_cpg_genes,
                      OrgDb    = org.Hs.eg.db,
                      keyType  = "SYMBOL",
                      ont      = "ALL",
                      universe = unique(gene_meta$SYMBOL))

# Shortened so the term fits on the y axis.
ec_cpg_go@result$Description[
  ec_cpg_go@result$Description == "positive regulation of supramolecular fiber organization"
] <- "regulation of supramolecular fiber organization"

suppl_fig3b <- dotplot(ec_cpg_go, font.size = 12) +
  scale_colour_gradient(low = "orange", high = "purple") +
  scale_size(range = c(5, 10), breaks = seq(0, 16, 4)) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(axis.text.x  = element_text(size = 12),
        axis.text.y  = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text  = element_text(size = 13),
        title        = element_text(size = 14))


# --- Suppl 3C-D: module scores of the two gene sets across cell populations ---

#' Score a gene set across a Seurat object's active identities
#'
#' Same call as Figure 2F, factored out because the panels below score two gene
#' sets against three groupings: all plaque populations, the SMC subclusters,
#' and the EC subclusters.
plot_module_score <- function(object, genes, panel_title, group_by = NULL) {
  scored <- AddModuleScore(object = object, assay = "RNA",
                           features = list(genes), ctrl = 5, name = "genes_cpg_")

  VlnPlot(scored, features = "genes_cpg_1", group.by = group_by, pt.size = 0) +
    theme_classic(base_size = 14, base_family = "sans") +
    labs(title = panel_title, y = "Module Score", x = NULL, fill = NULL) +
    theme(axis.text.x     = element_text(size = 11, angle = 45, hjust = 1),
          axis.text.y     = element_text(size = 11),
          axis.title.x    = element_text(size = 13),
          axis.title.y    = element_text(size = 13),
          plot.title      = element_text(size = 13, hjust = 0.5),
          legend.position = "none")
}

# The EC genes across all plaque populations - the counterpart of Figure 2F.
# `plaque_sc` still carries the Figure 2F labels from the section above.
suppl_fig3c <- plot_module_score(plaque_sc, ec_cpg_genes, NULL,
                                 group_by = "clusters_ct")

# Both gene sets across the SMC and EC subclusters of the endothelial-to-
# mesenchymal transition subset.
plaque_sc_smc <- subset(plaque_sc_endmt, idents = c("SMC1", "SMC2", "SMC3", "SMC4"))
plaque_sc_ec  <- subset(plaque_sc_endmt, idents = c("EC1", "EC2", "EC3", "EC4"))

suppl_fig3d_smc_in_smc <- plot_module_score(plaque_sc_smc, smc_cpg_genes, "SMC genes")
suppl_fig3d_ec_in_smc  <- plot_module_score(plaque_sc_smc, ec_cpg_genes,  "EC genes")
suppl_fig3d_smc_in_ec  <- plot_module_score(plaque_sc_ec,  smc_cpg_genes, "SMC genes")
suppl_fig3d_ec_in_ec   <- plot_module_score(plaque_sc_ec,  ec_cpg_genes,  "EC genes")




