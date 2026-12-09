# ==============================================================================
#  The three lead CpGs by ddPCR, in tissue and in plasma
# ==============================================================================
#
#  Run after 00_shared.R and the files numbered before this one.
#
# ==============================================================================

source("00_shared.R")


# ==============================================================================
#  FIGURE 4
#  The three lead CpGs are plaque-specific in tissue
# ==============================================================================

# ------------------------------------------------------------------------------
#  Preparing the tissue measurements
# ------------------------------------------------------------------------------

# Microarray: the signature atlas in long form, one row per CpG per cell type.
array_betas_long <- melt(
  data.frame(cpgs = rownames(atlas_beta), atlas_beta, check.names = FALSE),
  id.vars = "cpgs", variable.name = "Cell", value.name = "Methylation")

array_beta_cg12633739 <- array_betas_long[array_betas_long$cpgs == CPG1, ]
array_beta_cg24060527 <- array_betas_long[array_betas_long$cpgs == CPG2, ]
array_beta_cg10604646 <- array_betas_long[array_betas_long$cpgs == CPG3, ]

pbmcs   <- c("Monocytes", "B cells", "NK cells", "CD8T cells", "CD4T cells")
heart   <- c("Left atrium", "Left ventricle")
plaques <- c("Carotid plaques", "Carotid AE validation", "Carotid validation",
             "Aortic advanced validation", "Aortic early validation")

# ddPCR: one spreadsheet per CpG, each exported from QuantaSoft as a percentage
# of unmethylated droplets.
read_ddpcr_tissue <- function(path, already_unmethylated = TRUE) {
  dat <- read.xlsx(path)
  colnames(dat)[1:2] <- c("Tissue", "Methylation")

  dat$Methylation <- if (already_unmethylated) dat$Methylation / 100 else 1 - dat$Methylation
  dat$Tissue <- gsub("^PBMC$", "PBMCs", dat$Tissue)
  dat$Tissue <- gsub("Plaque endothelial cells", "Plaque ECs", dat$Tissue)
  dat$Tissue <- factor(dat$Tissue, levels = c("PBMCs", "Heart", "Plaque",
                                              "Myofibroblasts", "Plaque myofibroblasts",
                                              "ECs", "Plaque ECs"))
  dat
}

ddpcr_cpg1 <- read_ddpcr_tissue(ddpcr_tissue_files[[CPG1]], already_unmethylated = FALSE)
ddpcr_cpg2 <- read_ddpcr_tissue(ddpcr_tissue_files[[CPG2]])
ddpcr_cpg3 <- read_ddpcr_tissue(ddpcr_tissue_files[[CPG3]])

# Whole tissue feeds 4E-G; the sorted plaque cell populations feed 4H-J.
tissue_groups <- c("PBMCs", "Heart", "Plaque")
cell_groups   <- c("Myofibroblasts", "Plaque myofibroblasts", "ECs", "Plaque ECs")

ddpcr_tissue_cg12633739 <- droplevels(ddpcr_cpg1[ddpcr_cpg1$Tissue %in% tissue_groups, ])
ddpcr_tissue_cg24060527 <- droplevels(ddpcr_cpg2[ddpcr_cpg2$Tissue %in% tissue_groups, ])
ddpcr_tissue_cg10604646 <- droplevels(ddpcr_cpg3[ddpcr_cpg3$Tissue %in% tissue_groups, ])

ddpcr_cells_cg12633739 <- droplevels(ddpcr_cpg1[ddpcr_cpg1$Tissue %in% cell_groups, ])
ddpcr_cells_cg24060527 <- droplevels(ddpcr_cpg2[ddpcr_cpg2$Tissue %in% cell_groups, ])
ddpcr_cells_cg10604646 <- droplevels(ddpcr_cpg3[ddpcr_cpg3$Tissue %in% cell_groups, ])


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
#  Preparing the plasma ddPCR cohort
# ------------------------------------------------------------------------------

# One sheet per CpG. Study numbers were entered inconsistently - some with a
# leading "U", some without - so they are harmonised before merging.
add_u_prefix <- function(x) ifelse(startsWith(x, "U"), x, paste0("U", x))

read_ddpcr_plasma <- function(path) {
  read.xlsx(path) %>% mutate(STUDY_NUMBER = add_u_prefix(STUDY_NUMBER))
}

ddpcr_plasma_cpg1 <- read_ddpcr_plasma(ddpcr_plasma_files[[CPG1]])
ddpcr_plasma_cpg2 <- read_ddpcr_plasma(ddpcr_plasma_files[[CPG2]])
ddpcr_plasma_cpg3 <- read_ddpcr_plasma(ddpcr_plasma_files[[CPG3]])

# Merging against the clinical table takes the assayed samples down to 322.
# The samples lost are accounted for by the cohort's existing exclusions:
# patients whose plasma was not released, and those with a PCI, CABG or
# infarction between consent and sampling.
ddpcr_plasma_322 <- merge(ucorbio_clinical, ddpcr_plasma_cpg3, by = "STUDY_NUMBER")

#' Put the clinical groupings on the levels the figures expect
prepare_plasma_ddpcr <- function(dat) {
  dat %>%
    mutate(Combined_Group = factor(Combined_Group, levels = c("CAD", "No CAD")),
           Conclusion     = factor(Conclusion,
                                   levels = c("3-vessel CAD", "1-vessel CAD", "No CAD")),
           Burden         = burden_score[as.character(Conclusion)])
}

# The sheets report the unmethylated fraction as a percentage. Scaling by the
# sample's own cfDNA concentration converts it to ng of unmethylated target per
# ml of plasma, which is what Figures 5B-D plot.
as_cfdna_concentration <- function(fraction, cfdna_conc) {
  round(cfdna_conc * (fraction / 100), 2)
}

# cg10604646 was assayed in 284 of the 322
ddpcr_plasma_cg10604646 <- ddpcr_plasma_322 %>%
  filter(!is.na(Unmethylation_CpG3)) %>%
  prepare_plasma_ddpcr() %>%
  mutate(Unmethylation_CpG3_cfdna =
           as_cfdna_concentration(Unmethylation_CpG3, `cfDNA (ng/ml.plasma)`))

# Each CpG is scaled by the cfDNA concentration before the three are averaged,
# so the scaling happens per CpG - as for FAM101A in 3F.
ddpcr_plasma_combined <- ddpcr_plasma_322 %>%
  merge(ddpcr_plasma_cpg1, by = "STUDY_NUMBER") %>%
  merge(ddpcr_plasma_cpg2, by = "STUDY_NUMBER") %>%
  prepare_plasma_ddpcr() %>%
  mutate(across(c(Unmethylation_CpG1, Unmethylation_CpG2, Unmethylation_CpG3),
                ~ as_cfdna_concentration(.x, `cfDNA (ng/ml.plasma)`),
                .names = "{.col}_cfdna"),
         Mean_3CpGs_cfdna = rowMeans(cbind(Unmethylation_CpG1_cfdna,
                                           Unmethylation_CpG2_cfdna,
                                           Unmethylation_CpG3_cfdna)))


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

# Same burden score as Figure 3D, set up with the cohort above: beta = 0.33;
# p=0.006.
cpg3_burden_model <- lm(Unmethylation_CpG3_cfdna ~ Burden,
                        data = ddpcr_plasma_cg10604646)

fig5c <- group_boxplot(ddpcr_plasma_cg10604646, "Conclusion",
                       "Unmethylation_CpG3_cfdna",
                       ylab = paste0("Unmethylated ", CPG3, " log10(ng/ml plasma)"),
                       fill_cols = col_cad_3group,
                       transform = log10p1, x_text_size = 13) +
  stat_compare_means(comparisons = cad_comparisons, method = "t.test")


# ERNEST: Figure 5 CREW-IMAGO panels - unmethylated cg10604646 (%) by
# CCTA-determined plaque presence and by stenosis degree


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


# ERNEST: Suppl Fig 13 - cg12633739 and cg24060527 against coronary plaque
# presence and stenosis degree (CREW-IMAGO)
