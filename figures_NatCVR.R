# ==============================================================================
#  A plaque-specific DNA methylation signature detectable in cell-free DNA
# ==============================================================================
#
#  See README.md for what each figure shows and for the input objects this
#  script expects. Panels A of Figures 1, 2, 4 and 5 are schematics and have
#  no code.
#
#  Methylation is stored throughout as a beta value (0 = fully unmethylated,
#  1 = fully methylated). The plaque signature is a set of *un*methylated
#  marks, so the figures almost always plot `1 - beta`.
#
# ==============================================================================


# ------------------------------------------------------------------------------
#  Libraries
# ------------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(stringr)
library(reshape2)
library(ggplot2)
library(ggpubr)
library(scales)
library(pheatmap)
library(RColorBrewer)
library(nnls)           # cfDNA deconvolution (Figure 3)

library(limma)          # differential methylation (Figure 1)
library(randomForest)   # cell type classifier (Figure 1C)
library(pROC)           # multi-class AUC (Figure 1C)
library(caret)          # train/test split (Figure 1C)

library(DESeq2)         # bulk RNA-seq (Figure 2D)
library(clusterProfiler) # GO enrichment (Figure 2D)
library(org.Hs.eg.db)
library(Seurat)         # single-cell RNA-seq (Figures 2E-F)


# ------------------------------------------------------------------------------
#  Shared settings and helper functions
# ------------------------------------------------------------------------------

set.seed(123)

# The three lead CpGs, in the order they appear in Figures 4 and 5.
CPG1 <- "cg12633739"
CPG2 <- "cg24060527"
CPG3 <- "cg10604646"

# Extent of coronary atherosclerosis as an ordinal score, used as the predictor
# in the burden regressions of Figures 3D and 5C. 
burden_score <- c("No CAD" = 0, "1-vessel CAD" = 1, "3-vessel CAD" = 2)

# Fill colours used for the clinical groups throughout Figures 3 and 5.
col_cad_2group <- get_palette("npg", 7)[c(6, 3)]     # CAD, No CAD
col_cad_3group <- get_palette("npg", 5)[c(1, 4, 3)]  # 3-vessel, 1-vessel, No CAD
col_plaque_cells <- get_palette("npg", 5)[c(4, 3)]   # plaque ECs, myofibroblasts

# Every panel uses the same base theme; panels that differ (rotated x labels,
# no legend, ...) add a further theme() call on top.
theme_paper <- theme_classic() +
  theme(axis.text.x   = element_text(size = 13),
        axis.text.y   = element_text(size = 13),
        axis.title.x  = element_text(size = 13),
        axis.title.y  = element_text(size = 13),
        legend.title  = element_text(size = 14),
        legend.text   = element_text(size = 13),
        plot.title    = element_text(size = 14, hjust = 0.5),
        strip.text    = element_text(size = 13))


# Format a p-value the way it is printed on the figures.
format_p <- function(p, digits = 2) {
  ifelse(p < 0.001, "p<0.001", paste0("p=", signif(p, digits)))
}

# Z-score one CpG across the cell types of an atlas.
z_score <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)


#' Rank CpGs by how specifically unmethylated they are in each cell type
#'
#' Each CpG's unmethylated fraction (1 - beta) is expressed as a proportion of
#' the total across all cell types, so a CpG unmethylated in one cell type only
#' scores close to 1 for that type. The top `n` CpGs per cell type then form the
#' atlas. Both atlases in this study use hypomethylated markers only, matching
#' the plaque signature.
#'
#' @param dat         data.frame with a `cpgs` column followed by one column per
#'                    cell type.
#' @param n_per_type  number of CpGs to keep per cell type.
#' @return list with `per_type` (n x cell type matrix of CpG ids) and
#'         `all` (those ids as a single vector).
top_hypomethylated_cpgs <- function(dat, n_per_type = 100) {
  unmethylated <- 1 - dat[, -1]

  relative <- data.frame(t(apply(unmethylated, 1, function(x) x / sum(x))))
  rownames(relative) <- dat$cpgs

  per_type <- sapply(colnames(relative), function(cell_type) {
    rownames(slice_max(relative, .data[[cell_type]], n = n_per_type))
  })

  list(per_type = as.data.frame(per_type), all = as.vector(per_type))
}


#' Test the plaque signature against two null distributions in one dataset
#'
#' Asks whether the 63 signature CpGs are more strongly unmethylated in plaque
#' than you would expect from (a) any 63 CpGs at all, and (b) any 63 CpGs that
#' are already significantly hypomethylated in plaque in this dataset. The
#' second null is the stricter test.
#'
#' @param betas          matrix of beta values, CpGs x cell type, with one
#'                       column named "Plaques".
#' @param signature_cpgs the signature to test.
#' @param n_random       number of random draws per null distribution.
#' @return list with the observed mean z-score, both null distributions and
#'         both empirical p-values.
validate_signature <- function(betas, signature_cpgs, n_random = 1000) {

  # Differential methylation: plaque vs every other cell type in this dataset.
  group  <- ifelse(colnames(betas) == "Plaques", "Plaques", "Other_Cell_Types")
  design <- model.matrix(~ 0 + factor(group))
  colnames(design) <- levels(factor(group))

  fit <- lmFit(betas, design)
  fit <- contrasts.fit(fit, makeContrasts(Plaques - Other_Cell_Types, levels = design))
  fit <- eBayes(fit)

  results <- topTable(fit, adjust.method = "fdr", sort.by = "P", number = Inf)
  hypo_cpgs <- rownames(results)[results$P.Value < 0.05 & results$logFC < 0]

  # Z-score every CpG across cell types and keep the plaque column: a strongly
  # negative z-score means "unmethylated in plaque relative to everything else".
  z <- t(apply(betas, 1, z_score))
  plaque_z <- setNames(z[, "Plaques"], rownames(betas))

  observed <- mean(plaque_z[signature_cpgs], na.rm = TRUE)

  null_all <- replicate(n_random, {
    mean(plaque_z[sample(names(plaque_z), length(signature_cpgs), replace = FALSE)],
         na.rm = TRUE)
  })
  null_hypo <- replicate(n_random, {
    mean(plaque_z[sample(hypo_cpgs, length(signature_cpgs), replace = FALSE)],
         na.rm = TRUE)
  })

  list(observed  = observed,
       null_all  = null_all,
       null_hypo = null_hypo,
       p_all     = (sum(null_all  <= observed) + 1) / (n_random + 1),
       p_hypo    = (sum(null_hypo <= observed) + 1) / (n_random + 1))
}


#' Density plot of the two null distributions with the observed value marked
#'
#' @param res           output of validate_signature().
#' @param panel_title   title printed above the panel.
#' @param x_label_hypo  x position of the label over the orange (hypomethylated
#'                      CpG) null; defaults to its right-hand edge.
#' @param x_label_all   x position of the label over the blue (all CpG) null;
#'                      defaults to its left-hand edge.
plot_validation <- function(res, panel_title,
                            x_label_hypo = max(res$null_hypo),
                            x_label_all  = min(res$null_all),
                            label_size   = 4) {
  ggplot() +
    geom_density(data = data.frame(mean_z_score = res$null_all),
                 aes(x = mean_z_score), fill = "skyblue", color = "black", alpha = 0.7) +
    geom_density(data = data.frame(mean_z_score = res$null_hypo),
                 aes(x = mean_z_score), fill = "orange", color = "black", alpha = 0.5) +
    geom_vline(xintercept = res$observed, color = "red", linetype = "dashed", size = 1) +
    labs(title = panel_title, x = "Mean Z-Score", y = "Frequency") +
    theme_paper +
    annotate("text", x = x_label_hypo, y = 3, label = format_p(res$p_hypo, digits = 3),
             color = "black", size = label_size, vjust = -0.5, hjust = 0) +
    annotate("text", x = x_label_all,  y = 3, label = format_p(res$p_all,  digits = 3),
             color = "black", size = label_size, vjust = -0.5, hjust = 0)
}


#' Boxplot of a continuous measure across two or three clinical groups
#'
#' Used for every CAD vs no-CAD panel in Figures 3 and 5.
#'
#' @param transform    applied to the y values for display only; the Figure 5
#'                     panels plot log10(x + 1) while testing the raw scale.
#' @param x_text_size  x axis label size (12 in Figure 3, 13 in Figure 5).
group_boxplot <- function(dat, group, value, ylab, fill_cols,
                          transform = identity, x_text_size = 12) {
  ggplot(dat, aes(x = .data[[group]], y = transform(.data[[value]]),
                  fill = .data[[group]])) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) +
    theme_paper +
    theme(axis.text.x = element_text(size = x_text_size), legend.position = "none") +
    labs(title = NULL, y = ylab, x = NULL, fill = "Group") +
    scale_fill_manual(values = fill_cols)
}

log10p1 <- function(x) log10(x + 1)


#' Boxplot of one CpG across tissue groups (Figures 4B-G)
plot_cpg_by_tissue <- function(dat, cpg_id, fill_cols) {
  pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = dat)$p.value

  ggplot(dat, aes(x = Tissue, y = Methylation, fill = Tissue)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, color = fill_cols) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) +
    theme_paper +
    labs(title = NULL, y = paste("Proportion of unmethylated", cpg_id), x = NULL, fill = NULL) +
    scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
    scale_fill_manual(values = fill_cols) +
    coord_cartesian(ylim = c(0, 0.85)) +
    guides(fill = "none") +
    annotate("text", x = 2, y = 0.8, label = format_p(pval), size = 4.5)
}


#' Median and IQR of unmethylated fragments per group
#'
#' These are the numbers quoted in the text for every Figure 4 panel.
methylation_summary <- function(dat, group_col = "Tissue") {
  dat %>%
    dplyr::group_by(.data[[group_col]]) %>%
    dplyr::summarise(Median = median(Methylation, na.rm = TRUE),
                     Q1     = quantile(Methylation, 0.25, na.rm = TRUE),
                     Q3     = quantile(Methylation, 0.75, na.rm = TRUE),
                     IQR    = IQR(Methylation, na.rm = TRUE),
                     .groups = "drop")
}


#' Boxplot of one CpG in sorted plaque cell populations (Figures 4H-J)
#'
#' The panels carry no p-value label, but the myofibroblast vs EC comparison is
#' quoted in the text, so the test is reported to the console.
plot_cpg_by_plaque_cell <- function(dat, cpg_id) {
  pval <- wilcox.test(Methylation ~ Tissue, data = dat)$p.value
  message(cpg_id, " myofibroblasts vs ECs: ", format_p(pval))

  ggplot(dat, aes(x = Tissue, y = Methylation, fill = Tissue)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, color = col_plaque_cells) +
    geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) +
    theme_paper +
    labs(title = NULL, y = paste("Proportion of unmethylated", cpg_id), x = NULL, fill = NULL) +
    scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
    scale_fill_manual(values = col_plaque_cells) +
    coord_cartesian(ylim = c(0, 0.85)) +
    guides(fill = "none")
}




# ==============================================================================
#  FIGURE 1
#  A plaque-specific methylation signature and its validation
# ==============================================================================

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




# ==============================================================================
#  FIGURE 3
#  Plaque-derived cfDNA in plasma, by whole-genome methylation sequencing
# ==============================================================================

# ------------------------------------------------------------------------------
#  Deconvolution atlas: reference cell types plus the plaque signature
# ------------------------------------------------------------------------------

# Deconvolution uses a second, larger reference atlas of cell types. Plaque 
# is added to it as an extra column so that plaque-derived cfDNA 
# can be estimated alongside everything else.

deconv_atlas_beta_cpgs <- deconv_atlas_raw %>%
  dplyr::select(cpgs,
                `Monocytes/macrophages`, Granulocytes, `B cells`, `NK cells`,
                `T cells`, `Erythrocyte progenitors`, `Lung alveolar epithelium`,
                `Lung bronchus epithelium`, `Pancreas acinar cells`,
                `Pancreas alpha cells`, `Pancreas beta cells`,
                `Pancreas delta cells`, `Pancreas duct cells`, `Colon epithelium`,
                `Small intestine epithelium`, Keratinocytes,
                `Breast basal epithelium`, `Breast luminal epithelium`,
                `Bladder epithelium`, `Fallopian epithelium`,
                `Gallbladder epithelium`, `Gastric epithelium`,
                `Head/neck epithelium`, `Kidney epithelium`, `Ovary epithelium`,
                `Prostate epithelium`, `Thyroid epithelium`, Hepatocytes,
                `Bone osteoblasts`, Oligodendrocytes, Neurons, Adipocytes,
                `Skeletal muscle cells`, `Endothelial cells`,
                `Dermal fibroblasts`, `Heart fibroblasts`, Cardiomyocytes,
                `Smooth muscle cells`, Plaques)

# Top 63 per cell type, so that every cell type is represented by as many
# markers as the plaque signature has CpGs. Plaque's own markers are the
# signature itself.
deconv_hypo <- top_hypomethylated_cpgs(deconv_atlas_beta_cpgs,
                                       n_per_type = length(plaque_signature_63))

without_plaque <- function(res) {
  unlist(res$per_type[, colnames(res$per_type) != "Plaques"], use.names = FALSE)
}

deconv_atlas_cpgs <- unique(c(without_plaque(deconv_hypo), plaque_signature_63))

deconv_atlas <- deconv_atlas_beta_cpgs %>%
  filter(cpgs %in% deconv_atlas_cpgs) %>%
  arrange(match(cpgs, deconv_atlas_cpgs))

# dplyr drops row names, and the deconvolution below matches reference to
# samples on CpG id, so put them back before dropping the column.
rownames(deconv_atlas) <- deconv_atlas$cpgs
deconv_atlas <- dplyr::select(deconv_atlas, -cpgs)


# ------------------------------------------------------------------------------
#  Deconvolution of the plasma cfDNA methylomes
# ------------------------------------------------------------------------------

#' Estimate each cell type's contribution to a set of cfDNA methylomes
#'
#' Non-negative least squares per sample: the observed methylation profile is
#' modelled as a non-negative mixture of the reference cell type profiles.
#' Reference and samples are first reduced to the CpGs they share, in the
#' reference's order.
#'
#' @param samples   CpGs x samples matrix of cfDNA beta values.
#' @param reference CpGs x cell types atlas.
#' @return samples x cell types data.frame of nnls coefficients.
deconvolute <- function(samples, reference) {
  shared    <- intersect(rownames(reference), rownames(samples))
  reference <- as.matrix(reference[shared, ])
  samples   <- samples[shared, ]

  coefficients <- t(sapply(colnames(samples), function(sample) {
    nnls(reference, samples[, sample])$x
  }))
  colnames(coefficients) <- colnames(reference)
  as.data.frame(coefficients)
}

deconv_coefficients <- deconvolute(cfdna_betas, deconv_atlas)

# `deconv` used by the panels below is `deconv_coefficients` reshaped to long
# format, scaled to percentages and merged with the clinical table. That step is
# not in the script.


# ------------------------------------------------------------------------------
#  Figure 3A - total cfDNA concentration, CAD vs no CAD
# ------------------------------------------------------------------------------

cfdna_total_test <- t.test(`cfDNA.(ng/ml.plasma)` ~ Combined_Group, data = cfdna_clinical)

cfdna_total_means <- tapply(cfdna_clinical$`cfDNA.(ng/ml.plasma)`,
                            cfdna_clinical$Combined_Group, mean, na.rm = TRUE)

fig3a <- group_boxplot(cfdna_clinical, "Combined_Group", "cfDNA.(ng/ml.plasma)",
                       ylab = "cfDNA (ng/ml plasma)", fill_cols = col_cad_2group) +
  annotate("text", x = 1.5, y = 65,
           label = format_p(cfdna_total_test$p.value), size = 4.2, hjust = 0.5)


# ------------------------------------------------------------------------------
#  Figure 3B - cell type origin of cfDNA across the whole cohort
# ------------------------------------------------------------------------------

# Cell types contributing little on their own are pooled, so the panel shows the
# major sources plus plaque and cardiomyocytes, which are the ones of interest.
deconv <- deconv %>%
  mutate(Cells_grouped = case_when(
    Cells %in% c("T cells", "B cells") ~ "Lymphocytes",
    Cells %in% c("Monocytes", "Granulocytes", "NK cells", "Erythrocyte progenitors",
                 "Hepatocytes", "Endothelial cells", "Cardiomyocytes", "Plaques") ~ Cells,
    TRUE ~ "Other"))

# Order the boxes from the largest mean contribution to the smallest.
mean_proportions <- deconv %>%
  group_by(Cells_grouped) %>%
  summarize(Mean_Proportion = mean(Proportion, na.rm = TRUE)) %>%
  arrange(desc(Mean_Proportion))

deconv$Cells_grouped <- factor(deconv$Cells_grouped, levels = mean_proportions$Cells_grouped)

fig3b <- ggplot(deconv, aes(x = Cells_grouped, y = Proportion)) +
  geom_boxplot(outlier.size = 1, fill = "skyblue") +
  theme_paper +
  theme(axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
        plot.title  = element_text(size = 14),
        strip.text  = element_text(size = 10)) +
  labs(title = NULL, y = "Cell type origin of cfDNA ", x = NULL) +
  scale_y_continuous(labels = percent_format(scale = 1))


# ------------------------------------------------------------------------------
#  Figure 3C - plaque-derived cfDNA, CAD vs no CAD
# ------------------------------------------------------------------------------

deconv_plaque <- deconv[deconv$Cells == "Plaques", ]

# Cohort-wide plaque contribution quoted for Figure 3B: 0.9%, IQR 0.0-1.6%.
plaque_cfdna_overall <- summary(deconv_plaque$Proportion)

# Group means quoted for Figure 3C: 1.0% in CAD vs 0.2% in no CAD.
mean_plaque_cfdna <- tapply(deconv_plaque$Proportion, deconv_plaque$Combined_Group, mean)

plaque_cfdna_test <- t.test(Proportion ~ Combined_Group, data = deconv_plaque)

fig3c <- group_boxplot(deconv_plaque, "Combined_Group", "Proportion",
                       ylab = "Proportion of cfDNA from plaque",
                       fill_cols = col_cad_2group) +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  annotate("text", x = 1.5, y = 4.5,
           label = format_p(plaque_cfdna_test$p.value), size = 4, hjust = 0.5)


# ------------------------------------------------------------------------------
#  Figure 3D - plaque-derived cfDNA by coronary disease burden
# ------------------------------------------------------------------------------

cad_comparisons <- list(c("1-vessel CAD", "No CAD"),
                        c("3-vessel CAD", "1-vessel CAD"),
                        c("3-vessel CAD", "No CAD"))

# p-cfDNA against extent of atherosclerosis: beta = 0.58; p=0.0076.
deconv_plaque$Burden <- burden_score[as.character(deconv_plaque$Conclusion)]
plaque_burden_model <- lm(Proportion ~ Burden, data = deconv_plaque)

fig3d <- group_boxplot(deconv_plaque, "Conclusion", "Proportion",
                       ylab = "Proportion of cfDNA from plaque",
                       fill_cols = col_cad_3group) +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  stat_compare_means(comparisons = cad_comparisons, method = "t.test")


# ------------------------------------------------------------------------------
#  Figure 3E - cardiomyocyte-derived cfDNA, as a comparison
# ------------------------------------------------------------------------------

deconv_cardio <- deconv[deconv$Cells == "Cardiomyocytes", ]

# Cohort-wide cardiomyocyte contribution quoted in the text: 0.8%, IQR 0.0-1.2%.
cardio_cfdna_overall <- summary(deconv_cardio$Proportion)

# Group means quoted for this panel: 0.9% in CAD vs 0.3% in no CAD.
mean_cardio_cfdna <- tapply(deconv_cardio$Proportion, deconv_cardio$Combined_Group, mean)

cardio_cfdna_test <- t.test(Proportion ~ Combined_Group, data = deconv_cardio)

fig3e <- group_boxplot(deconv_cardio, "Combined_Group", "Proportion",
                       ylab = "Proportion of cfDNA from cardiomyocytes",
                       fill_cols = col_cad_2group) +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  annotate("text", x = 1.5, y = 6.5,
           label = format_p(cardio_cfdna_test$p.value), size = 4, hjust = 0.5)


# ------------------------------------------------------------------------------
#  Figure 3F - targeted FAM101A methylation in the same plasma samples
# ------------------------------------------------------------------------------

# 12 CpGs across the FAM101A region; the first four columns are annotation.
fam101a <- readRDS("betas_FAM101A_region.RDS")
rownames(fam101a) <- paste0("cpg", 1:12)
fam101a <- data.frame(t(fam101a[, -(1:4)]))
fam101a$STUDY_NUMBER <- rownames(fam101a)

fam101a <- merge(fam101a,
                 cfdna_clinical[, c("STUDY_NUMBER", "Sex", "Conclusion", "Indication",
                                    "Combined_Group", "cfDNA.(ng/ml.plasma)")],
                 by = "STUDY_NUMBER", all.x = FALSE)

fam101a_long <- pivot_longer(fam101a, cols = starts_with("cpg"),
                             names_to = "CpG", values_to = "Methylation")

# Input is percent methylated; convert to the unmethylated fraction.
fam101a_long$Methylation <- 1 - (fam101a_long$Methylation / 100)
fam101a_long$Conclusion  <- factor(fam101a_long$Conclusion,
                                   levels = c("3-vessel CAD", "1-vessel CAD", "No CAD"))

# Average over the 12 CpGs per patient, then scale by that patient's cfDNA
# concentration so the readout is ng of unmethylated FAM101A per ml of plasma.
fam101a_mean <- fam101a_long %>%
  group_by(STUDY_NUMBER) %>%
  summarise(Mean_Methylation = mean(Methylation, na.rm = TRUE),
            Sex              = first(Sex),
            Conclusion       = first(Conclusion),
            Indication       = first(Indication),
            Combined_Group   = first(Combined_Group),
            cfDNA_conc       = first(`cfDNA.(ng/ml.plasma)`)) %>%
  mutate(Unmethylated_FAM101A = Mean_Methylation * cfDNA_conc)

fam101a_test <- t.test(Unmethylated_FAM101A ~ Combined_Group, data = fam101a_mean)

fig3f <- group_boxplot(fam101a_mean, "Combined_Group", "Unmethylated_FAM101A",
                       ylab = "Unmethylated FAM101A (ng/ml plasma)",
                       fill_cols = col_cad_2group) +
  annotate("text", x = 1.5, y = 6.5,
           label = format_p(fam101a_test$p.value), size = 4, hjust = 0.5)




# ==============================================================================
#  FIGURE 4
#  The three lead CpGs are plaque-specific in tissue
# ==============================================================================

# ------------------------------------------------------------------------------
#  Figures 4B-D - microarray methylation in PBMCs, heart and plaque
# ------------------------------------------------------------------------------

#' Reshape long-format microarray betas into the three tissue groups
prepare_tissue_betas <- function(dat) {
  dat %>%
    filter(Cell %in% c(pbmcs, plaques, heart)) %>%
    mutate(Tissue = case_when(Cell %in% plaques ~ "Plaque",
                              Cell %in% pbmcs   ~ "PBMCs",
                              Cell %in% heart  ~ "Heart"),
           Tissue = factor(Tissue, levels = c("PBMCs", "Heart", "Plaque")),
           Methylation = 1 - Methylation)
}

tissue_colors <- scales::hue_pal()(5)[c(1, 4, 2)]   # PBMCs, Heart, Plaque

tissue_array_cpg1 <- prepare_tissue_betas(array_beta_cg12633739)
tissue_array_cpg2 <- prepare_tissue_betas(array_beta_cg24060527)
tissue_array_cpg3 <- prepare_tissue_betas(array_beta_cg10604646)

fig4b <- plot_cpg_by_tissue(tissue_array_cpg1, CPG1, tissue_colors)
fig4c <- plot_cpg_by_tissue(tissue_array_cpg2, CPG2, tissue_colors)
fig4d <- plot_cpg_by_tissue(tissue_array_cpg3, CPG3, tissue_colors)

# Medians and IQRs per tissue, quoted in the text for each panel.
array_summary <- lapply(list(cg12633739 = tissue_array_cpg1,
                             cg24060527 = tissue_array_cpg2,
                             cg10604646 = tissue_array_cpg3),
                        methylation_summary)


# ------------------------------------------------------------------------------
#  Figures 4E-G - the same three CpGs measured by ddPCR
# ------------------------------------------------------------------------------

fig4e <- plot_cpg_by_tissue(ddpcr_tissue_cg12633739, CPG1, tissue_colors)
fig4f <- plot_cpg_by_tissue(ddpcr_tissue_cg24060527, CPG2, tissue_colors)
fig4g <- plot_cpg_by_tissue(ddpcr_tissue_cg10604646, CPG3, tissue_colors)

ddpcr_tissue_summary <- lapply(list(cg12633739 = ddpcr_tissue_cg12633739,
                                    cg24060527 = ddpcr_tissue_cg24060527,
                                    cg10604646 = ddpcr_tissue_cg10604646),
                               methylation_summary)


# ------------------------------------------------------------------------------
#  Figures 4H-J - ddPCR in sorted plaque endothelial cells and myofibroblasts
# ------------------------------------------------------------------------------

# Shorten the labels; the panels are already annotated as plaque cell types.
shorten_plaque_cells <- function(dat) {
  dat$Tissue <- gsub("Plaque myofibroblasts", "Myofibroblasts", dat$Tissue)
  dat$Tissue <- gsub("Plaque ECs", "ECs", dat$Tissue)
  dat
}

ddpcr_cells_cpg1 <- shorten_plaque_cells(ddpcr_cells_cg12633739)
ddpcr_cells_cpg2 <- shorten_plaque_cells(ddpcr_cells_cg24060527)
ddpcr_cells_cpg3 <- ddpcr_cells_cg10604646
ddpcr_cells_cpg3$Tissue <- factor(ddpcr_cells_cpg3$Tissue,
                                  levels = c("ECs", "Myofibroblasts"))

fig4h <- plot_cpg_by_plaque_cell(ddpcr_cells_cpg1, CPG1)
fig4i <- plot_cpg_by_plaque_cell(ddpcr_cells_cpg2, CPG2)
fig4j <- plot_cpg_by_plaque_cell(ddpcr_cells_cpg3, CPG3)

ddpcr_cells_summary <- lapply(list(cg12633739 = ddpcr_cells_cpg1,
                                   cg24060527 = ddpcr_cells_cpg2,
                                   cg10604646 = ddpcr_cells_cpg3),
                              methylation_summary)




# ==============================================================================
#  FIGURE 5
#  The three lead CpGs measured in plasma cfDNA by ddPCR
# ==============================================================================

# ------------------------------------------------------------------------------
#  Figure 5B - unmethylated cg10604646 in plasma, CAD vs no CAD
# ------------------------------------------------------------------------------

cpg3_plasma_test <- t.test(Unmethylation_CpG3_cfdna ~ Combined_Group,
                           data = ddpcr_plasma_cg10604646)

# Group means quoted in the text: 0.53 vs 0.18 ng/ml.
mean_cpg3_plasma <- tapply(ddpcr_plasma_cg10604646$Unmethylation_CpG3_cfdna,
                           ddpcr_plasma_cg10604646$Combined_Group, mean, na.rm = TRUE)

fig5b <- group_boxplot(ddpcr_plasma_cg10604646, "Combined_Group",
                       "Unmethylation_CpG3_cfdna",
                       ylab = paste0("Unmethylated ", CPG3, " log10(ng/ml plasma)"),
                       fill_cols = col_cad_2group,
                       transform = log10p1, x_text_size = 13) +
  scale_y_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, by = 0.3)) +
  annotate("text", x = 1.5, y = 1,
           label = format_p(cpg3_plasma_test$p.value), size = 4, hjust = 0.5)


# ------------------------------------------------------------------------------
#  Figure 5C - the same measure by coronary disease burden
# ------------------------------------------------------------------------------

# Same burden score as Figure 3D: beta = 0.33; p=0.006.
ddpcr_plasma_cg10604646$Burden <-
  burden_score[as.character(ddpcr_plasma_cg10604646$Conclusion)]

cpg3_burden_model <- lm(Unmethylation_CpG3_cfdna ~ Burden,
                        data = ddpcr_plasma_cg10604646)

fig5c <- group_boxplot(ddpcr_plasma_cg10604646, "Conclusion",
                       "Unmethylation_CpG3_cfdna",
                       ylab = paste0("Unmethylated ", CPG3, " log10(ng/ml plasma)"),
                       fill_cols = col_cad_3group,
                       transform = log10p1, x_text_size = 13) +
  stat_compare_means(comparisons = cad_comparisons, method = "t.test")


# ------------------------------------------------------------------------------
#  Figure 5D - combined signal from all three CpGs
# ------------------------------------------------------------------------------

# `Mean_3CpGs_cfdna` is the mean across the three CpGs of the per-CpG
# unmethylated fraction already multiplied by the sample's cfDNA concentration,
# so the scaling happens before averaging (as for FAM101A in Figure 3F).
combined_plasma_test <- t.test(Mean_3CpGs_cfdna ~ Combined_Group,
                               data = ddpcr_plasma_combined)

# Group means quoted in the text: 0.36 vs 0.20 ng/ml.
mean_combined_plasma <- tapply(ddpcr_plasma_combined$Mean_3CpGs_cfdna,
                               ddpcr_plasma_combined$Combined_Group, mean, na.rm = TRUE)

fig5d <- group_boxplot(ddpcr_plasma_combined, "Combined_Group", "Mean_3CpGs_cfdna",
                       ylab = "Unmethylated combined signal log10(ng/ml plasma)",
                       fill_cols = col_cad_2group,
                       transform = log10p1, x_text_size = 13) +
  scale_y_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, by = 0.3)) +
  annotate("text", x = 1.5, y = 1,
           label = format_p(combined_plasma_test$p.value), size = 4, hjust = 0.5)
