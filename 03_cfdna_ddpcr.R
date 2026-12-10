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



# ------------------------------------------------------------------------------
#  Figures 5E-F - preparing the CREW-IMAGO ddPCR measurements
# ------------------------------------------------------------------------------

library(openxlsx)
library(dplyr)
library(ggplot2)


crew_imago_dir <- "nat_CVR/CREW_IMAGO"

# One workbook per CpG, exported from QuantaSoft as methylated and unmethylated
# concentrations (copies/ul). CREW-IMAGO participant (two plates) are
# read; each plate block gives the column of the sample id and its first row,
# with the methylated and unmethylated concentrations in the next two columns.
crew_ddpcr_files <- list(
  cg12633739 = list(
    path   = file.path(crew_imago_dir, "CpG1_cg12633739/inputs/All results ddPCR CpG1_cg12633739.xlsx"),
    blocks = list(list(sheet = "Plate1", id_col = 2, first_row = 4),
                  list(sheet = "Plate2", id_col = 2, first_row = 4))),
  cg24060527 = list(
    path   = file.path(crew_imago_dir, "CpG2_cg24060527/inputs/All results ddPCR CpG2_cg24060527.xlsx"),
    blocks = list(list(sheet = "Blad1", id_col = 2, first_row = 4),
                  list(sheet = "Blad1", id_col = 8, first_row = 4))),
  cg10604646 = list(
    path   = file.path(crew_imago_dir, "Data CpG3 adjusted to new threshold.xlsx"),
    blocks = list(list(sheet = "Plate 1", id_col = 1, first_row = 2),
                  list(sheet = "Plate 2", id_col = 1, first_row = 2))))

# CCTA findings (any plaque, maximal stenosis grade 0-2, plaque volumes), risk
# factors and the cfDNA isolation batch, one row per woman.
crew_clinical <- read.csv(file.path(crew_imago_dir, "CpG2_cg24060527/inputs/analysis_df.csv"))[
  , c("CI_ID", "Age", "batch", "any_athero", "stenosis", "BMI", "bdsys",
      "labchol", "labhdl", "labldl", "Smoking_status", "Diabetes", "TotalPV",
      "TotalPV_Fibrous", "TotalPV_Fibfat", "TotalPV_Necrotic", "TotalPV_Calcium")]

# The ddPCR report flags wells by colour: red = failed (no methylated signal),
# orange = dubious. Both are left out, as are wells without methylated template.
qc_colours <- c(FFFF0000 = "red", FFFFC000 = "orange")

# A sample counts as "present" at >= 10 unmethylated copies/ul. It is only used for the outlier fence.
present_copies <- 10

#' Red / orange flags of the sample-id cells of one sheet
read_qc_colours <- function(path, sheet, id_col) {
  fills <- lapply(loadWorkbook(path)$styleObjects, function(so) {
    fg  <- so$style$fill$fillFg
    rgb <- unname(fg[trimws(names(fg)) == "rgb"])        # openxlsx stores it as " rgb"
    if (so$sheet != sheet || length(rgb) != 1) return(NULL)
    data.frame(row = so$rows, col = so$cols, rgb = rgb)
  })
  bind_rows(fills) %>%
    filter(col == id_col, rgb %in% names(qc_colours)) %>%
    transmute(row, QC_colour = unname(qc_colours[rgb])) %>%
    distinct(row, .keep_all = TRUE)
}

#' One plate block: sample, concentrations and QC flag
read_ddpcr_block <- function(path, block, plate) {
  cells <- read.xlsx(path, sheet = block$sheet, colNames = FALSE,
                     skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  rows  <- block$first_row:nrow(cells)
  data.frame(CI_ID  = trimws(cells[rows, block$id_col]),
             Plate  = plate,
             row    = rows,
             M_conc = suppressWarnings(as.numeric(cells[rows, block$id_col + 1])),
             U_conc = suppressWarnings(as.numeric(cells[rows, block$id_col + 2]))) %>%
    left_join(read_qc_colours(path, block$sheet, block$id_col), by = "row")
}

#' All CREW-IMAGO wells of one CpG, with QC and the unmethylated fraction (%)
read_ddpcr_crew <- function(file) {
  bind_rows(lapply(seq_along(file$blocks), function(i)
    read_ddpcr_block(file$path, file$blocks[[i]], paste("Plate", i)))) %>%
    filter(grepl("^CI[0-9]+$", CI_ID)) %>%
    mutate(QC_colour     = coalesce(QC_colour, ""),
           QC            = case_when(QC_colour == "red" | !(M_conc > 0) ~ "failed",
                                     QC_colour == "orange"               ~ "dubious",
                                     TRUE                                ~ "ok"),
           Unmethylation = 100 * U_conc / (U_conc + M_conc),
           Present       = U_conc >= present_copies)
}

#' Drop present samples above the Tukey fence (Q3 + 1.5 IQR), with
#' the fence set on `fence_plates`
drop_tukey_outliers <- function(dat, fence_plates) {
  ref   <- dat %>% filter(Present, Plate %in% fence_plates, Unmethylation > 0)
  q     <- quantile(log10(ref$Unmethylation), c(0.25, 0.75))
  fence <- 10^(q[[2]] + 1.5 * (q[[2]] - q[[1]]))
  dat %>% filter(!(Present & Unmethylation > fence))
}

#' Rank-based inverse normal transform, standardised: effects are "per SD"
rank_normal <- function(x) {
  z <- qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
  (z - mean(z)) / sd(z)
}

#' Put the CCTA groupings on the levels the figures and models expect
prepare_crew_ddpcr <- function(dat) {
  dat %>%
    mutate(Plaque   = factor(any_athero, levels = c(1, 0),
                             labels = c("Plaque", "No plaque")),
           Stenosis = factor(stenosis, levels = c(2, 1, 0),
                             labels = c("Stenosis\ngrade 2", "Stenosis\ngrade 1",
                                        "No plaque\n(grade 0)")),
           Signal_z = rank_normal(Unmethylation),
           batch    = factor(batch))
}

#' Valid wells of one CpG merged with CCTA, outliers removed
crew_ddpcr_set <- function(cpg, fence_plates) {
  read_ddpcr_crew(crew_ddpcr_files[[cpg]]) %>%
    filter(QC == "ok") %>%
    merge(crew_clinical, by = "CI_ID") %>%
    drop_tukey_outliers(fence_plates) %>%
    prepare_crew_ddpcr()
}


crew_cg12633739 <- crew_ddpcr_set(CPG1, fence_plates = c("Plate 1", "Plate 2"))
crew_cg24060527 <- crew_ddpcr_set(CPG2, fence_plates = c("Plate 1", "Plate 2"))
crew_cg10604646 <- crew_ddpcr_set(CPG3, fence_plates = c("Plate 1", "Plate 2"))

crew_sets <- list(cg10604646 = crew_cg10604646,
                  cg12633739 = crew_cg12633739,
                  cg24060527 = crew_cg24060527)


# ------------------------------------------------------------------------------
#  Figures 5E-F and Supplementary Figure 13 - shared tests and plotting
# ------------------------------------------------------------------------------

#' Two-sided Mann-Whitney p; exact when the smaller group has at most 8 values
#' and there are no ties, otherwise normal with tie and continuity correction
mann_whitney_p <- function(a, b) {
  exact <- min(length(a), length(b)) <= 8 && !anyDuplicated(c(a, b))
  suppressWarnings(wilcox.test(a, b, exact = exact, correct = TRUE)$p.value)
}

#' Pairwise Mann-Whitney p-values between stenosis grades 2, 1 and 0
stenosis_pairs <- function(dat) {
  g <- split(dat$Unmethylation, dat$stenosis)
  c(g2_vs_g1 = mann_whitney_p(g[["2"]], g[["1"]]),
    g2_vs_g0 = mann_whitney_p(g[["2"]], g[["0"]]),
    g1_vs_g0 = mann_whitney_p(g[["1"]], g[["0"]]))
}

#' Logistic regression of plaque on the rank-normalised signal
plaque_model <- function(dat, covariates = NULL) {
  glm(reformulate(c("Signal_z", covariates), "any_athero"), family = binomial, data = dat)
}

# Symmetric log axis: linear below 0.01%, log above, so that samples with no
# unmethylated signal sit at 0.
symlog_trans <- function(threshold = 0.01, lin_scale = 0.6) {
  a <- lin_scale / (1 - 1 / 10)
  scales::trans_new(
    "symlog",
    function(x) ifelse(abs(x) <= threshold, x / threshold * a,
                       sign(x) * (a + log10(abs(x) / threshold))),
    function(y) ifelse(abs(y) <= a, y * threshold / a,
                       sign(y) * threshold * 10^(abs(y) - a)))
}

#' Box (median, IQR) and whiskers (furthest point within 1.5 IQR) on the raw %
box_stats <- function(x) {
  q   <- quantile(x, c(0.25, 0.5, 0.75))
  iqr <- q[[3]] - q[[1]]
  data.frame(lower = q[[1]], middle = q[[2]], upper = q[[3]],
             ymin  = min(x[x >= q[[1]] - 1.5 * iqr]),
             ymax  = max(x[x <= q[[3]] + 1.5 * iqr]))
}

#' Unmethylated fraction (%) by group, one dot per woman
crew_boxplot <- function(dat, group, cpg, fill_cols, ymax, x_text_size = 13) {
  n     <- table(dat[[group]])
  boxes <- dat %>% group_by(.data[[group]]) %>% summarise(box_stats(Unmethylation))
  set.seed(7)
  ggplot(dat, aes(x = .data[[group]], y = Unmethylation)) +
    geom_boxplot(data = boxes, inherit.aes = FALSE, stat = "identity",
                 aes(x = .data[[group]], lower = lower, middle = middle, upper = upper,
                     ymin = ymin, ymax = ymax, fill = .data[[group]]),
                 width = 0.72, staplewidth = 0) +
    geom_jitter(width = 0.3, height = 0, size = 1.2, alpha = 0.85, stroke = 0) +
    scale_fill_manual(values = fill_cols, guide = "none") +
    scale_x_discrete(labels = paste0(names(n), "\n(n=", n, ")")) +
    scale_y_continuous(trans = symlog_trans(), limits = c(-0.004, ymax),
                       breaks = c(0, 0.01, 0.1, 1, 10),
                       labels = c("0", "0.01", "0.1", "1", "10")) +
    labs(x = NULL, y = paste0("Unmethylated ", cpg, " (% of total)")) +
    theme_classic() +
    theme(axis.text.x = element_text(size = x_text_size, colour = "black"))
}

#' Bracket with a p-value between two groups, at height y (%)
p_bracket <- function(x0, x1, y, p, drop = 1.35) {
  list(annotate("segment", x = c(x0, x0, x1), xend = c(x0, x1, x1),
                y = c(y / drop, y, y), yend = c(y, y, y / drop)),
       annotate("text", x = (x0 + x1) / 2, y = y * 1.12, label = format_p(p),
                vjust = 0, size = 3.5))
}

#' Plaque panel: plaque vs no plaque with logistic p
crew_plaque_plot <- function(dat, cpg) {
  p <- coef(summary(plaque_model(dat)))["Signal_z", "Pr(>|z|)"]
  crew_boxplot(dat, "Plaque", cpg, fill_cols = col_cad_2group, ymax = 500) +
    annotate("text", x = 1.5, y = 300, label = format_p(p), size = 4, hjust = 0.5)
}

#' Stenosis panel: grades 2 / 1 / 0 with pairwise Mann-Whitney brackets
crew_stenosis_plot <- function(dat, cpg) {
  p <- stenosis_pairs(dat)
  crew_boxplot(dat, "Stenosis", cpg, fill_cols = col_cad_3group, ymax = 5000) +
    p_bracket(1, 2, 150,  p[["g2_vs_g1"]]) +
    p_bracket(2, 3, 150,  p[["g1_vs_g0"]]) +
    p_bracket(1, 3, 1500, p[["g2_vs_g0"]])
}


# ------------------------------------------------------------------------------
#  Figure 5E - unmethylated cg10604646 by CCTA plaque presence (CREW-IMAGO)
# ------------------------------------------------------------------------------

# 64 women with plaque vs 55 without; p = 0.017 (logistic regression).
fig5e <- crew_plaque_plot(crew_cg10604646, CPG3)


# ------------------------------------------------------------------------------
#  Figure 5F - the same signal by maximal stenosis grade
# ------------------------------------------------------------------------------

# Grades 2 / 1 / 0: 6, 58 and 55 women.
fig5f <- crew_stenosis_plot(crew_cg10604646, CPG3)



# ------------------------------------------------------------------------------
#  Old Figure 5D - combined signal from all three CpGs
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




# ------------------------------------------------------------------------------
#  Supplementary Figure 13 - cg12633739 and cg24060527 against plaque presence
#  and stenosis degree (CREW-IMAGO)
# ------------------------------------------------------------------------------

figS13a <- crew_plaque_plot(crew_cg12633739, CPG1)
figS13b <- crew_stenosis_plot(crew_cg12633739, CPG1)
figS13c <- crew_plaque_plot(crew_cg24060527, CPG2)
figS13d <- crew_stenosis_plot(crew_cg24060527, CPG2)




# ==============================================================================
#  MODELLING RISK FACTORS CLINCAL SCORES
#  Shared helpers for both cohorts
# ==============================================================================

#' Percentile rank (0-100], the outcome for ordinal or skewed phenotypes
pct_rank <- function(x) rank(x, ties.method = "average") / length(x) * 100

#' AUC in its Mann-Whitney form
auc_y <- function(y, s) {
  r  <- rank(s)
  n1 <- sum(y == 1)
  n0 <- length(y) - n1
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Logistic regression: OR per unit of `term`, Wald 95% CI and p
logit_or <- function(formula, data, term) {
  cf <- summary(glm(formula, data = data, family = binomial))$coefficients[term, ]
  c(or = exp(cf[[1]]),
    lo = exp(cf[[1]] - qnorm(0.975) * cf[[2]]),
    hi = exp(cf[[1]] + qnorm(0.975) * cf[[2]]),
    p  = cf[[4]])
}

#' Linear regression with HC3 standard errors (normal-based CI and p)
ols_hc3 <- function(formula, data, term) {
  fit <- lm(formula, data = data)
  X   <- model.matrix(fit)
  h   <- hatvalues(fit)
  # leverage-1 points (e.g. the only woman of a batch) carry no information on `term`
  w   <- ifelse(h > 1 - 1e-8, 0, residuals(fit) / (1 - h))
  B   <- solve(crossprod(X))
  V   <- B %*% crossprod(X * w) %*% B
  est <- coef(fit)[[term]]
  se  <- sqrt(V[term, term])
  c(est = est, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se,
    p = 2 * pnorm(-abs(est / se)))
}

# Added value of a marker over a baseline logistic model:
#  - cross-validated AUC from 200 repetitions of 5-fold CV, folds stratified by
#    outcome and identical for the baseline and baseline + marker models;
#  - 95% CIs for both AUCs and their difference from a percentile bootstrap
#    (3,000 resamples) of the repetition-averaged out-of-fold predictions;
#  - likelihood-ratio test and marker OR from the full-sample model.

#' Logistic predictions for a test fold from a model fitted on the training fold
fit_predict <- function(X_train, y_train, X_test) {
  mu <- colMeans(X_train)
  s  <- apply(X_train, 2, sd)
  s[s == 0 | is.na(s)] <- 1
  Z_train <- cbind(1, sweep(sweep(X_train, 2, mu), 2, s, "/"))
  Z_test  <- cbind(1, sweep(sweep(X_test,  2, mu), 2, s, "/"))
  b <- suppressWarnings(glm.fit(Z_train, y_train, family = binomial(),
                                control = glm.control(maxit = 100)))$coefficients
  b[is.na(b)] <- 0
  as.vector(plogis(Z_test %*% b))
}

#' Repeated stratified k-fold CV of the baseline (X0) and extended (X1) models
cv_auc_pair <- function(X0, X1, y, reps = 200, k = 5, seed = 11) {
  set.seed(seed)
  n   <- length(y)
  pos <- which(y == 1)
  neg <- which(y == 0)
  mean_p0 <- mean_p1 <- numeric(n)
  auc0 <- auc1 <- numeric(reps)
  for (r in seq_len(reps)) {
    p0 <- p1 <- numeric(n)
    i1 <- pos[sample.int(length(pos))]
    i0 <- neg[sample.int(length(neg))]
    for (f in seq_len(k)) {
      test  <- c(i1[seq(f, length(i1), by = k)], i0[seq(f, length(i0), by = k)])
      train <- setdiff(seq_len(n), test)
      p0[test] <- fit_predict(X0[train, , drop = FALSE], y[train], X0[test, , drop = FALSE])
      p1[test] <- fit_predict(X1[train, , drop = FALSE], y[train], X1[test, , drop = FALSE])
    }
    mean_p0 <- mean_p0 + p0 / reps
    mean_p1 <- mean_p1 + p1 / reps
    auc0[r] <- auc_y(y, p0)
    auc1[r] <- auc_y(y, p1)
  }
  list(auc0 = mean(auc0), auc1 = mean(auc1), p0 = mean_p0, p1 = mean_p1)
}

#' Percentile bootstrap CIs for the two AUCs and their difference
bootstrap_auc_ci <- function(y, p0, p1, B = 3000, seed = 5) {
  set.seed(seed)
  n <- length(y)
  A0 <- A1 <- D <- numeric(0)
  for (b in seq_len(B)) {
    i <- sample.int(n, n, replace = TRUE)
    if (length(unique(y[i])) < 2) next
    a0 <- auc_y(y[i], p0[i])
    a1 <- auc_y(y[i], p1[i])
    A0 <- c(A0, a0); A1 <- c(A1, a1); D <- c(D, a1 - a0)
  }
  q <- function(v) quantile(v, c(0.025, 0.975), names = FALSE)
  list(base = q(A0), with = q(A1), delta = q(D))
}

#' Added value of `marker` over the `base` predictors for outcome y (0/1), in
#' complete-case data; `extra_adj` gives a further marker OR (e.g. batch)
added_value <- function(dat, base, marker, extra_adj = NULL) {
  y   <- dat$y
  X0  <- as.matrix(dat[, base, drop = FALSE])
  mk  <- rank_normal(dat[[marker]])
  X1  <- cbind(X0, mk = mk)
  cv  <- cv_auc_pair(X0, X1, y)
  ci  <- bootstrap_auc_ci(y, cv$p0, cv$p1)
  df1 <- data.frame(y = y, X0, mk = mk)
  fit_base <- glm(reformulate(base, "y"), data = df1, family = binomial)
  fit_mk   <- glm(reformulate(c(base, "mk"), "y"), data = df1, family = binomial)
  cf  <- summary(fit_mk)$coefficients["mk", ]
  out <- data.frame(
    n = nrow(dat), n_events = sum(y),
    auc_base   = cv$auc0, auc_base_lo   = ci$base[1], auc_base_hi   = ci$base[2],
    auc_marker = cv$auc1, auc_marker_lo = ci$with[1], auc_marker_hi = ci$with[2],
    delta_auc  = cv$auc1 - cv$auc0, delta_lo = ci$delta[1], delta_hi = ci$delta[2],
    lrt_p = pchisq(2 * (as.numeric(logLik(fit_mk)) - as.numeric(logLik(fit_base))), 1,
                   lower.tail = FALSE),
    or_marker = exp(cf[[1]]),
    or_lo     = exp(cf[[1]] - qnorm(0.975) * cf[[2]]),
    or_hi     = exp(cf[[1]] + qnorm(0.975) * cf[[2]]),
    p_marker  = cf[[4]])
  if (!is.null(extra_adj)) {
    df1$adj <- factor(dat[[extra_adj]])
    r <- logit_or(reformulate(c(base, "mk", "adj"), "y"), df1, "mk")
    out$or_marker_adj <- r[["or"]]
    out$p_marker_adj  <- r[["p"]]
  }
  out
}




# ==============================================================================
#  MODELLING - CREW-IMAGO
#  Women aged 45-55 with a history of preeclampsia; coronary CT angiography
# ==============================================================================

# ------------------------------------------------------------------------------
#  Plaque presence
# ------------------------------------------------------------------------------

# Logistic regression of any plaque on the rank-normalised signal (OR per SD),
# unadjusted (primary) and adjusted for age and isolation batch; Mann-Whitney
# test and AUC (bootstrap 95% CI) as rank-based summaries.
# cg10604646: OR 1.60 (1.09-2.36), p = 0.017; adjusted 1.69, p = 0.048.
crew_plaque <- bind_rows(lapply(names(crew_sets), function(cpg) {
  dat <- crew_sets[[cpg]]
  a   <- dat$Unmethylation[dat$any_athero == 1]
  b   <- dat$Unmethylation[dat$any_athero == 0]
  set.seed(1)
  boot <- replicate(3000, auc_y(c(rep(1, length(a)), rep(0, length(b))),
                                c(sample(a, replace = TRUE), sample(b, replace = TRUE))))
  unadj <- logit_or(any_athero ~ Signal_z, dat, "Signal_z")
  adj   <- logit_or(any_athero ~ Signal_z + Age + batch, dat, "Signal_z")
  data.frame(cpg, n = nrow(dat), n_plaque = length(a), n_no_plaque = length(b),
             median_plaque = median(a), median_no_plaque = median(b),
             mwu_p  = mann_whitney_p(a, b),
             auc    = auc_y(dat$any_athero, dat$Unmethylation),
             auc_lo = quantile(boot, 0.025, names = FALSE),
             auc_hi = quantile(boot, 0.975, names = FALSE),
             or_unadj = unadj[["or"]], or_unadj_lo = unadj[["lo"]],
             or_unadj_hi = unadj[["hi"]], p_unadj = unadj[["p"]],
             or_age_batch = adj[["or"]], or_age_batch_lo = adj[["lo"]],
             or_age_batch_hi = adj[["hi"]], p_age_batch = adj[["p"]])
}))


# ------------------------------------------------------------------------------
#  Maximal stenosis grade (0 = no plaque, 1, 2)
# ------------------------------------------------------------------------------

# Percentile rank of the grade regressed on the rank-normalised signal (HC3
# SEs), in percentile points per SD, unadjusted and adjusted for age and batch;
# Spearman correlation, Kruskal-Wallis and pairwise Mann-Whitney tests.
# cg10604646: rho = 0.20, p = 0.031.
crew_stenosis <- bind_rows(lapply(names(crew_sets), function(cpg) {
  dat    <- crew_sets[[cpg]] %>% filter(!is.na(stenosis)) %>% mutate(rk = pct_rank(stenosis))
  unadj  <- ols_hc3(rk ~ Signal_z, dat, "Signal_z")
  adj    <- ols_hc3(rk ~ Signal_z + Age + batch, dat, "Signal_z")
  trend  <- suppressWarnings(cor.test(dat$Unmethylation, dat$stenosis,
                                      method = "spearman", exact = FALSE))
  pairs  <- stenosis_pairs(dat)
  data.frame(cpg, n = nrow(dat),
             n_grade0 = sum(dat$stenosis == 0), n_grade1 = sum(dat$stenosis == 1),
             n_grade2 = sum(dat$stenosis == 2),
             spearman_rho = unname(trend$estimate), spearman_p = trend$p.value,
             kruskal_p = kruskal.test(Unmethylation ~ factor(stenosis), dat)$p.value,
             mwu_p_2v1 = pairs[["g2_vs_g1"]], mwu_p_2v0 = pairs[["g2_vs_g0"]],
             mwu_p_1v0 = pairs[["g1_vs_g0"]],
             est_unadj = unadj[["est"]], lo_unadj = unadj[["lo"]],
             hi_unadj = unadj[["hi"]], p_unadj = unadj[["p"]],
             est_age_batch = adj[["est"]], lo_age_batch = adj[["lo"]],
             hi_age_batch = adj[["hi"]], p_age_batch = adj[["p"]])
}))


# ------------------------------------------------------------------------------
#  Relative plaque composition (women with plaque and a measured volume)
# ------------------------------------------------------------------------------

# Each component as % of total plaque volume; its percentile rank regressed on
# the rank-normalised signal (re-ranked within these women, HC3), unadjusted
# and adjusted for age and batch; Benjamini-Hochberg FDR across the components.
plaque_components <- c(Fibrous         = "TotalPV_Fibrous",
                       Fibrofatty      = "TotalPV_Fibfat",
                       `Necrotic core` = "TotalPV_Necrotic",
                       Calcified       = "TotalPV_Calcium")

crew_composition <- bind_rows(lapply(names(crew_sets), function(cpg) {
  with_plaque <- crew_sets[[cpg]] %>% filter(any_athero == 1, !is.na(TotalPV))
  res <- bind_rows(lapply(names(plaque_components), function(k) {
    dat <- with_plaque %>%
      mutate(frac = 100 * .data[[plaque_components[[k]]]] / TotalPV) %>%
      filter(!is.na(frac)) %>%
      mutate(Signal_z = rank_normal(Unmethylation), rk = pct_rank(frac))
    unadj <- ols_hc3(rk ~ Signal_z, dat, "Signal_z")
    adj   <- ols_hc3(rk ~ Signal_z + Age + batch, dat, "Signal_z")
    data.frame(cpg, component = k, n = nrow(dat),
               spearman_rho = suppressWarnings(cor(dat$Unmethylation, dat$frac, method = "spearman")),
               spearman_p   = suppressWarnings(cor.test(dat$Unmethylation, dat$frac,
                                                        method = "spearman", exact = FALSE))$p.value,
               est_unadj = unadj[["est"]], lo_unadj = unadj[["lo"]],
               hi_unadj = unadj[["hi"]], p_unadj = unadj[["p"]],
               est_age_batch = adj[["est"]], lo_age_batch = adj[["lo"]],
               hi_age_batch = adj[["hi"]], p_age_batch = adj[["p"]])
  }))
  res %>% mutate(fdr_unadj     = p.adjust(p_unadj, "BH"),
                 fdr_age_batch = p.adjust(p_age_batch, "BH"))
}))


# ------------------------------------------------------------------------------
#  Added value for plaque over SCORE2 and over core risk factors
# ------------------------------------------------------------------------------

#' SCORE2, women, low-risk region: 10-year risk (%), recalibrated
score2_women_low <- function(age, smoker, sbp, diabetes, tchol, hdl) {
  ca <- (age - 60) / 5
  x  <- 0.4648 * ca + 0.7744 * smoker + 0.3131 * (sbp - 120) / 20 + 0.8096 * diabetes +
        0.1002 * (tchol - 6) - 0.2606 * (hdl - 1.3) / 0.5 -
        0.1088 * ca * smoker - 0.0277 * ca * (sbp - 120) / 20 - 0.0226 * ca * (tchol - 6) +
        0.0613 * ca * (hdl - 1.3) / 0.5 - 0.1272 * ca * diabetes
  uncalibrated <- 1 - 0.9776^exp(x)
  100 * (1 - exp(-exp(-0.738 + 0.7019 * log(-log(1 - uncalibrated)))))
}

# SCORE2 is entered as log(risk), with current smoking = Smoking_status code 3.
# The core model holds age, SBP, LDL, HDL, BMI and smoking (former, current).
crew_baselines <- list(
  "SCORE2 (women, low-risk region)" = "logSCORE2",
  "Core risk factors (age, SBP, LDL, HDL, BMI, smoking)" =
    c("Age", "bdsys", "labldl", "labhdl", "BMI", "smoke1", "smoke3"))

# Quoted in the table: cg10604646 over SCORE2, AUC 0.68 -> 0.69, LRT p = 0.018;
# over core risk factors, AUC 0.60 -> 0.66, LRT p = 0.006.
crew_added_value <- bind_rows(lapply(names(crew_sets), function(cpg) {
  dat <- crew_sets[[cpg]] %>%
    filter(!is.na(Smoking_status)) %>%
    mutate(y         = any_athero,
           logSCORE2 = log(score2_women_low(Age, as.numeric(Smoking_status == 3), bdsys,
                                            as.numeric(Diabetes == "YES"), labchol, labhdl)),
           smoke1    = as.numeric(Smoking_status == 1),
           smoke3    = as.numeric(Smoking_status == 3))
  bind_rows(lapply(names(crew_baselines), function(baseline) {
    base <- crew_baselines[[baseline]]
    cc   <- dat[complete.cases(dat[, c(base, "Unmethylation", "y")]), ]
    cbind(cohort = "CREW-IMAGO", cpg, baseline,
          added_value(cc, base, "Unmethylation", extra_adj = "batch"))
  }))
}))




# ==============================================================================
#  MODELLING - UCORBIO
#  Patients referred for coronary angiography; outcome CAD vs no CAD
# ==============================================================================

# The 322 UCORBIO patients with clinical and plasma ddPCR data (in 03_cfdna_ddpcr.R
# the same table is built as ddpcr_plasma_322 plus the CpG1 and CpG2 sheets).
ucorbio_env <- new.env()
load(file.path(crew_imago_dir, "..", "data_available_AE", "clin_uco_flt_lab_322_dd_mixed.Rdata"),
     envir = ucorbio_env)
ucorbio_ddpcr <- get(ls(ucorbio_env)[1], envir = ucorbio_env)

# The marker is the unmethylated fraction scaled by the cfDNA concentration
# (unmethylated cfDNA, ng/ml plasma), as in Figures 5B-D. No outliers removed.
ucorbio_markers <- c(cg10604646 = "Unmethylation_CpG3_cfdna",
                     cg12633739 = "Unmethylation_CpG1_cfdna",
                     cg24060527 = "Unmethylation_CpG2_cfdna")

yes_no <- function(x) ifelse(x == "Yes", 1, ifelse(x == "No", 0, NA))

#' ESC RF-CL pre-test probability of obstructive CAD (%)
#' from age, sex, chest-pain type (1 non-anginal, 2 atypical, 3 typical),
#' diabetes, hypertension, dyslipidaemia and smoking 
esc_rfcl <- function(age, male, chest_pain, diabetes, hypertension, dyslipidaemia, smoking) {
  cp_term <- case_when(chest_pain == 1                 ~ 0,
                       chest_pain == 2                 ~ log(1.88),
                       chest_pain == 3 & diabetes == 1 ~ log(4.91),
                       chest_pain == 3                 ~ log(7.36))
  lp <- -7.539 + log(1.85) / 10 * age + log(3.79) * male + cp_term + log(2.29) * diabetes +
        log(1.40) * hypertension + log(1.53) * dyslipidaemia + log(1.59) * smoking
  round(100 * plogis(lp), 1)
}


ucorbio_ddpcr <- ucorbio_ddpcr %>%
  mutate(y           = as.numeric(Combined_Group == "CAD"),
         sex_male    = ifelse(Sex == "Male", 1, ifelse(Sex == "Female", 0, NA)),
         diabetes_n  = yes_no(Diabetes),
         hypert_n    = yes_no(Hypertension),
         smoking_n   = yes_no(Smoking),
         statins_n   = yes_no(Statins),
         dyslip_n    = yes_no(Hypercholesterolemia),
         TotalChol   = `Total cholesterol`,
         chest_pain  = case_when(trimws(Indication2) == "stabiele AP"     ~ 3L,
                                 trimws(Indication2) == "dyspnoe"         ~ 2L,
                                 trimws(Indication2) == "stille ischemie" ~ 1L),
         chest_pain_all = case_when(Indication == "Infarction" ~ 3L,
                                    Indication == "Other"      ~ 1L,
                                    TRUE                       ~ chest_pain),
         CADC     = esc_rfcl(Age, sex_male, chest_pain, diabetes_n,
                                   hypert_n, dyslip_n, smoking_n),
         CADC_all = esc_rfcl(Age, sex_male, chest_pain_all, diabetes_n,
                                   hypert_n, dyslip_n, smoking_n))


ucorbio_stable <- ucorbio_ddpcr %>% filter(Indication == "Stable CAD")

ucorbio_clinical_model <- c("Age", "sex_male", "diabetes_n", "hypert_n",
                            "smoking_n", "TotalChol", "HDL", "statins_n")

ucorbio_baselines <- list(
  list(label = "Fitted clinical model (8 covariates), stable CAD indication (primary)",
       data  = ucorbio_stable, base = ucorbio_clinical_model),
  list(label = "Fitted clinical model (8 covariates), full cohort",
       data  = ucorbio_ddpcr,  base = ucorbio_clinical_model),
  list(label = "ESC RF-CL score, stable CAD indication",
       data  = ucorbio_stable, base = "CADC"),
  list(label = "ESC RF-CL score, full cohort (forced chest-pain type)",
       data  = ucorbio_ddpcr,  base = "CADC_all"))

# Quoted in the text: cg10604646 over the fitted clinical model (stable CAD),
# AUC 0.74 -> 0.76, LRT p = 0.017; over the ESC RF-CL score, 0.71 -> 0.73,
# LRT p = 0.014.
ucorbio_added_value <- bind_rows(lapply(ucorbio_baselines, function(b) {
  bind_rows(lapply(names(ucorbio_markers), function(cpg) {
    marker <- ucorbio_markers[[cpg]]
    cc     <- b$data[complete.cases(b$data[, c(b$base, marker, "y")]), ]
    cbind(cohort = "UCORBIO", cpg, baseline = b$label, added_value(cc, b$base, marker))
  }))
}))
