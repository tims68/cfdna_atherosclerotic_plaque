# ==============================================================================
#  A plaque-specific DNA methylation signature detectable in cell-free DNA
#  Shared settings, constants and helper functions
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
library(tibble)
library(purrr)
library(rstatix)       
library(stringr)
library(reshape2)
library(ggplot2)
library(ggpubr)
library(scales)
library(pheatmap)
library(RColorBrewer)
library(openxlsx)       # ddPCR result sheets (Figures 4 and 5)
library(nnls)           # cfDNA deconvolution (Figure 3)
library(mice)           # imputation of the cfDNA methylomes (Figure 3)

library(minfi)          # raw array processing (atlas construction)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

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

# The pairwise comparisons bracketed on the burden panels of Figures 3D and 5C.
cad_comparisons <- list(c("1-vessel CAD", "No CAD"),
                        c("3-vessel CAD", "1-vessel CAD"),
                        c("3-vessel CAD", "No CAD"))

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




