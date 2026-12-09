# ==============================================================================
#  Plasma cfDNA by whole-genome methylation sequencing
# ==============================================================================
#
#  Run after 00_shared.R and the files numbered before this one.
#
# ==============================================================================

source("00_shared.R")


# ==============================================================================
#  FIGURE 3
#  Plaque-derived cfDNA in plasma, by whole-genome methylation sequencing
# ==============================================================================

# ------------------------------------------------------------------------------
#  Preparing the cfDNA methylomes  (produces `cfdna_betas`)
# ------------------------------------------------------------------------------
#
#  The plasma cfDNA methylomes are reduced to the CpGs the deconvolution atlas
#  also measures - 6,667 of them - and the remaining gaps are imputed. Coverage
#  per CpG varies between samples in cfDNA sequencing, so roughly 8%
#  of the matrix is missing before imputation.

# The sequencing methylomes are stored as percentages; rescale to the 0-1
# beta scale.
cfdna_betas_all <- cfdna_betas_raw / 100

cfdna_shared_cpgs <- intersect(rownames(deconv_atlas_betas),
                               rownames(cfdna_betas_all))

cfdna_betas_shared <- cfdna_betas_all[cfdna_shared_cpgs, ]

# Fraction missing before imputation, quoted in the Methods.
cfdna_missing_pct <- 100 * mean(is.na(cfdna_betas_shared))

# Predictive mean matching
cfdna_mice <- mice(cfdna_betas_shared, m = 3, maxit = 20,
                   method = "pmm", seed = 222)

cfdna_betas <- complete(cfdna_mice, 1)
rownames(cfdna_betas) <- rownames(cfdna_betas_shared)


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

# Reported as percentages throughout Figure 3.
deconv_coefficients <- deconvolute(cfdna_betas, deconv_atlas) * 100

# Reshape to one row per sample per cell type and attach the clinical table.
# The nnls coefficients are already on a percentage scale, so `Proportion` is a
# percentage throughout Figure 3; dividing by 100 before multiplying by the
# cfDNA concentration gives that cell type's contribution in ng/ml plasma.
deconv <- deconv_coefficients %>%
  mutate(STUDY_NUMBER   = cfdna_clinical$STUDY_NUMBER,
         Sex            = cfdna_clinical$Sex,
         Indication     = cfdna_clinical$Indication,
         Conclusion     = factor(cfdna_clinical$Conclusion,
                                 levels = c("3-vessel CAD", "1-vessel CAD", "No CAD")),
         Combined_Group = ifelse(cfdna_clinical$Conclusion == "No CAD", "No CAD", "CAD"),
         CRP            = cfdna_clinical$CRP,
         cfDNA_plasma   = cfdna_clinical$`cfDNA.(ng/ml.plasma)`) %>%
  gather(key = "Cells", value = "Proportion", colnames(deconv_coefficients)) %>%
  mutate(Cells = factor(Cells, levels = unique(Cells)),
         cfDNA_from_cell = (Proportion / 100) * cfDNA_plasma)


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


# ERNEST: Suppl Fig 4 - plaque-derived cfDNA across ACS subtypes (OPTICO-ACS)


# --- Suppl 5: the three candidate CpGs with the strongest CAD association ---

suppl5_cpgs <- c(CPG3, "cg11609668", "cg22060817")

suppl5_data <- cfdna_betas_all[suppl5_cpgs, ] %>%
  as.data.frame() %>%
  rownames_to_column("CpG") %>%
  pivot_longer(-CpG, names_to = "STUDY_NUMBER", values_to = "Methylation") %>%
  mutate(Unmethylation = 1 - Methylation) %>%
  left_join(cfdna_clinical %>%
              mutate(STUDY_NUMBER = as.character(STUDY_NUMBER)) %>%
              dplyr::select(STUDY_NUMBER, Combined_Group),
            by = "STUDY_NUMBER")

# One CAD vs no-CAD test per CpG, labelled with the p-value and an arrow
# naming the group with the higher mean.
suppl5_stats <- suppl5_data %>%
  group_by(CpG) %>%
  t_test(Unmethylation ~ Combined_Group) %>%
  add_significance("p") %>%
  mutate(
    group_means = map(CpG, ~ suppl5_data %>%
                        filter(CpG == .x) %>%
                        group_by(Combined_Group) %>%
                        summarise(mean_val = mean(Unmethylation), .groups = "drop") %>%
                        arrange(desc(mean_val))),
    higher_in = map_chr(group_means, ~ as.character(.x$Combined_Group[1])),
    label     = paste0("p=", signif(p, 2), "\n↑ ", higher_in)) %>%
  add_xy_position(x = "CpG")

suppl_fig5 <- ggplot(suppl5_data,
                     aes(x = CpG, y = Unmethylation, fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7,
               position = position_dodge(width = 0.8)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2,
                                              dodge.width = 0.8),
              alpha = 0.6, size = 1.5) +
  scale_y_continuous(labels = percent_format(scale = 100)) +
  scale_fill_manual(values = col_cad_2group, name = "Group") +
  labs(x = NULL, y = "Proportion of unmethylated fragments") +
  theme_paper +
  stat_pvalue_manual(suppl5_stats, label = "label", tip.length = 0.01,
                     hide.ns = TRUE, inherit.aes = FALSE)




