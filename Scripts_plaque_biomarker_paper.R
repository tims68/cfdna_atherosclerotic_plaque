############################# Figure 1 ############################

# Figure 1B

cpg_look_up_old_atlas_ave_plaque_cpgs = full_msetsq_all_celltypes_average_plaque_3 %>%
  dplyr::select(cpgs, Monocytes, Neutrophils, B_cells, NK_cells, CD8T_cells, CD4T_cells, Erythrocyte_progenitors, Lung_epithelial_cells, Pancreatic_acinar_cells, Pancreatic_beta_cells, Pancreatic_duct_cells, Colon_epithelial_cells, Keratinocytes, Mammary_epithelial_cells, Hepatocytes, Dermal_fibroblasts, Mammary_fibroblasts, Ileum_fibroblasts, Chondrocytes, Cortical_neurons, Adipocytes, Vascular_ECs, Mammary_ECs, Left_atrium, Left_ventricle, Vascular_SMCs, Plaques) %>%
  rename_all(~ str_replace_all(., "_", " "))

cpg_look_up_old_atlas_ave_plaque = cpg_look_up_old_atlas_ave_plaque_cpgs[,-1]

get_hypo_cpgs_per_tissue = function(dat){
  dat_r = 1 - dat[,-1]
  data = data.frame(t(apply(dat_r,1,function(x){x/sum(x)})))
  rownames(data) = dat$cpgs
  matrix_hypo = matrix(NA, nrow = 100, ncol = ncol(data)) # change to 20 for atlas figure
  list_hypo_cpgs = c()
  for (i in 1:length(colnames(data))){
    sub = data %>% slice_max(data[,i], n=100) # change to 20 for atlas figure
    sub2 = rownames(sub)
    list_hypo_cpgs = c(list_hypo_cpgs, sub2)
    matrix_hypo[,i] = sub2
  }
  dat_hypo = data.frame(matrix_hypo)
  colnames(dat_hypo) = colnames(data)
  result_hypo <- list(dat_hypo = dat_hypo, list_hypo_cpgs = list_hypo_cpgs)
  return(result_hypo)
}

get_hyper_cpgs_per_tissue = function(dat){
  data = data.frame(t(apply(dat[,-1],1,function(x){x/sum(x)})))
  rownames(data) = dat$cpgs
  matrix_hyper = matrix(NA, nrow = 100, ncol = ncol(data)) # change to 20 for atlas figure
  list_hyper_cpgs = c()
  for (i in 1:length(colnames(data))){
    sub = data %>% slice_max(data[,i], n=100) # change to 20 for atlas figure
    sub2 = rownames(sub)
    list_hyper_cpgs = c(list_hyper_cpgs, sub2)
    matrix_hyper[,i] = sub2
  }
  dat_hyper = data.frame(matrix_hyper)
  colnames(dat_hyper) = colnames(data)
  result_hyper2 <- list(dat_hyper = dat_hyper, list_hyper_cpgs = list_hyper_cpgs)
  return(result_hyper)
}

result_hypo2 = get_hypo_cpgs_per_tissue(cpg_look_up_old_atlas_ave_plaque_cpgs)
result_hyper2 = get_hyper_cpgs_per_tissue(cpg_look_up_old_atlas_ave_plaque_cpgs)
atlas_hypo_cpgs_per_tissue2 = result_hypo2$dat_hypo
atlas_hyper_cpgs_per_tissue2 = result_hyper2$dat_hyper



# 13 plaque cpgs are lost when you exclude vascular_plaque_cpgs
test = atlas_hypo_cpgs_per_tissue2$Plaques
sum(!test %in% atlas_hypo_cpgs_per_tissue2$Plaques)




# Full atlas: 5800 --> unique atlas: 5084
# Full atlas: 5400 --> unique atlas: 4866 (newest altas without vascular plaque SMCs)
atlas_cpgs_old = unique(c(result_hypo2$list_hypo_cpgs, result_hyper2$list_hyper_cpgs))

# Full atlas: 2900 --> unique atlas: 2539
# Full atlas: 2700 --> unique atlas: 2475 (newest altas without vascular plaque SMCs)
atlas_cpgs_old_hypo = unique(result_hypo2$list_hypo_cpgs)

# Full atlas: 5800 --> unique atlas: 4866
atlas_cpgs_old = unique(c(result_hypo22$list_hypo_cpgs, result_hyper22$list_hyper_cpgs)) 
# Full atlas: 2900 --> unique atlas: 2475
atlas_cpgs_old_hypo = unique(result_hypo22$list_hypo_cpgs)

old_methylation_atlas2 = cpg_look_up_old_atlas_ave_plaque_cpgs %>%
  filter(cpgs %in% atlas_cpgs_old_hypo) %>%
  arrange(match(cpgs, atlas_cpgs_old_hypo)) %>%
  select(names(.), -cpgs)

legend_breaks <- seq(0, 1, by = 0.2)  
legend_labels <- paste0(legend_breaks * 100, "%")

my_hclust_gene <- hclust(dist(old_methylation_atlas2), method = "complete")
my_gene_col <- cutree(tree = my_hclust_gene, k = 2)
sub = rep("x", 2475)
my_gene_col2 = data.frame(my_gene_col, sub)

set.seed(1984)
my_random <- as.factor(sample(x = 1:2, size = nrow(old_methylation_atlas2), replace = TRUE))
my_gene_col2$random <- my_random
my_gene_col2 = my_gene_col2[,!colnames(my_gene_col2) %in% "sub"]

p = pheatmap(1-old_methylation_atlas2, cutree_rows = 2, angle_col = 45, fontsize = 13, show_rownames = F, 
             annotation_names_row = F, color = colorRampPalette(rev(brewer.pal(9, "PuBu")))(100)[80:5], 
             cluster_cols = F, cluster_rows = F, fontsize_col =  13, legend_breaks = legend_breaks, 
             legend_labels = legend_labels, width = 10,  height = 10, annotation_row = my_gene_col2)



# Figure 1C

library(randomForest)
library(pROC)
library(caret)

set.seed(123)  # Ensure reproducibility

# Define your previously identified plaque-specific CpGs
plaque_cpgs <- atlas_hypo_cpgs_per_tissue2$Plaques

# Identify plaque samples
plaque_samples <- grep("^Plaques", colnames(cpg_look_up_old_atlas_plaque), value = TRUE)

# Downsample plaques to 20 samples
downsampled_plaques <- sample(plaque_samples, 20)

# Select final dataset: keep all other cell types & only 20 plaque samples
selected_samples <- c(setdiff(colnames(cpg_look_up_old_atlas_plaque), plaque_samples), downsampled_plaques)
balanced_data <- cpg_look_up_old_atlas_plaque[, selected_samples]

# Keep only top plaque-specific CpGs
balanced_data <- balanced_data[plaque_cpgs, ] 

# Create labels for classification
cell_types <- gsub("_\\d+$", "", colnames(balanced_data))
balanced_data <- as.data.frame(t(balanced_data))  # Transpose: samples as rows
balanced_data$label <- as.factor(cell_types)  # Multi-class labels

# Split dataset into 70% training, 30% test
trainIndex <- createDataPartition(balanced_data$label, p = 0.7, list = FALSE, times = 1)
train_data <- balanced_data[trainIndex, ]
test_data <- balanced_data[-trainIndex, ]

# Remove labels from training & test sets
train_labels <- train_data$label
test_labels <- test_data$label
train_data <- train_data[, colnames(train_data) != "label"]
test_data <- test_data[, colnames(test_data) != "label"]


# Stepwise feature selection: adding top CpGs one by one and evaluating AUC
auc_results <- c()
selected_cpgs <- colnames(train_data)

for (i in 1:length(selected_cpgs)) {
  subset_train <- train_data[, 1:i, drop = FALSE]
  subset_test <- test_data[, 1:i, drop = FALSE]
  
  rf_model <- randomForest(subset_train, train_labels, ntree = 500, importance = TRUE)
  predictions <- predict(rf_model, subset_test, type = "prob")
  
  # Compute multi-class AUC (One-vs-Rest approach)
  multi_auc <- multiclass.roc(test_labels, predictions)
  
  auc_results <- c(auc_results, multi_auc$auc)
  
  cat("Top", i, "CpGs - Multi-Class AUC:", multi_auc$auc, "\n")
}

# Find the best number of CpGs based on highest AUC
best_n_cpgs <- which.max(auc_results)
cat("Best number of CpGs:", best_n_cpgs, "\n")


table(test_labels,predictions)

auc_df <- data.frame(
  CpG_Count = 1:length(auc_results),
  AUC = auc_results)

optimal_cpgs <- which.max(auc_df$AUC)

Fig_1B_1 = ggplot(auc_df, aes(x = CpG_Count, y = AUC)) +
  geom_line(color = "blue") +
  #geom_point(size = 2, color = "red") +
  geom_vline(xintercept = optimal_cpgs, linetype = "dashed", color = "black") +
  annotate("text", x = 85, y = 0.85, 
           label = paste(optimal_cpgs, "CpGs"), 
           vjust = -1, color = "black", size = 4) +
  labs(title = "Cell type prediction",
       x = "Number of CpGs Included",
       y = "AUC") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_blank(),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 13, hjust = 0.5),
        strip.text = element_text(size = 13)) 

ggsave("Final figures/Fig.1/Fig_1B_1.pdf", plot = Fig_1B_1, width = 3.5, height = 3, units = "in", dpi = 300)

plaque_signature_63 = atlas_hypo_cpgs_per_tissue2$Plaques[1:63]


# Figure 1D

group <- ifelse(colnames(cpg_look_up_old_atlas_ave_plaque_rep) == "Plaques", "Plaques", "Other_Cell_Types")

design <- model.matrix(~ 0 + factor(group))
colnames(design) <- levels(factor(group))

fit <- lmFit(cpg_look_up_old_atlas_ave_plaque_rep, design)
contrast_matrix <- makeContrasts(Plaques - Other_Cell_Types, levels=design)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract the top differentially methylated CpGs (sorted by p-value)
results_plaque_rep <- topTable(fit2, adjust.method = "fdr", sort.by = "P", number = Inf)
results_plaque_rep$Name <- rownames(results_plaque_rep)

diff_cpgs_plaque_rep = results_plaque_rep$Name[results_plaque_rep$P.Value < 0.05 & results_plaque_rep$logFC < 0]



#### Z-scores

calculate_z_scores <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# n= 348,797 CpGs
z_scores_plaque_dataset2 <- as.data.frame(t(apply(cpg_look_up_old_atlas_ave_plaque_rep, 1, calculate_z_scores)))
rownames(z_scores_plaque_dataset2) <- rownames(cpg_look_up_old_atlas_ave_plaque_rep)


load("plaque_signature_63.Rdata")

old_seed_auc <- .Random.seed
save(old_seed_auc, file = "old_seed_auc.Rdata")

set.seed(123)

plaque_z_scores2 <- z_scores_plaque_dataset2[, "Plaques", drop = FALSE]

random_means_diff2 <- replicate(1000, {
  random_cpgs <- sample(rownames(z_scores_plaque_dataset2), 63, replace = FALSE)
  mean(plaque_z_scores2[random_cpgs, ], na.rm = TRUE)
})

random_means_diff_rep2 <- replicate(1000, {
  random_cpgs <- sample(diff_cpgs_plaque_rep, 63, replace = FALSE)
  mean(plaque_z_scores2[random_cpgs, ], na.rm = TRUE)
})

random_means_df2 <- data.frame(mean_z_score = random_means_diff2)
random_means_diff_rep_df2 <- data.frame(mean_z_score = random_means_diff_rep2)

save(random_means_df2, file = "random_means_df2.Rdata")
save(random_means_diff_rep_df2, file = "random_means_diff_rep_df2.Rdata")

selected_63_mean2 <- mean(plaque_z_scores2[plaque_signature_63, ], na.rm = TRUE)

p_value_random <- (sum(random_means_diff2 <= selected_63_mean2) + 1) / (length(random_means_diff2) + 1)
p_value_diff_cpgs <- (sum(random_means_diff_rep2 <= selected_63_mean2) + 1) / (length(random_means_diff_rep2) + 1)

Fig_1B_2 <- ggplot() +
  geom_density(data = random_means_df2, aes(x = mean_z_score), 
               fill = "skyblue", color = "black", alpha = 0.7) +
  geom_density(data = random_means_diff_rep_df2, aes(x = mean_z_score), 
               fill = "orange", color = "black", alpha = 0.5) +
  geom_vline(aes(xintercept = selected_63_mean2), color = "red", linetype = "dashed", size = 1) +
  labs(title = "Carotid AE Validation", 
       x = "Mean Z-Score",
       y = "Frequency") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_blank(),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 13, hjust = 0.5),
        strip.text = element_text(size = 13)) +
  annotate("text", x = -0.8, y = 3, label = paste("p<0.001"), 
           color = "black", size = 4.5, vjust = -0.5, hjust = 0) +
  annotate("text", x = max(random_means_diff_rep2), y = 3, label = paste("p<0.001"), 
           color = "black", size = 4.5, vjust = -0.5, hjust = 0)



# Figure 1E

group <- ifelse(colnames(cpg_look_up_old_atlas_ave_plaque_val) == "Plaques", "Plaques", "Other_Cell_Types")

design <- model.matrix(~ 0 + factor(group))
colnames(design) <- levels(factor(group))

fit <- lmFit(cpg_look_up_old_atlas_ave_plaque_val, design)
contrast_matrix <- makeContrasts(Plaques - Other_Cell_Types, levels=design)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract the top differentially methylated CpGs (sorted by p-value)
results_plaque_val <- topTable(fit2, adjust.method = "fdr", sort.by = "P", number = Inf)
results_plaque_val$Name <- rownames(results_plaque_val)

diff_cpgs_plaque_val = results_plaque_val$Name[results_plaque_val$P.Value < 0.05 & results_plaque_val$logFC < 0]



#### Z-scores

calculate_z_scores <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# n= 348,957 CpGs
z_scores_plaque_dataset3 <- as.data.frame(t(apply(cpg_look_up_old_atlas_ave_plaque_val, 1, calculate_z_scores)))
rownames(z_scores_plaque_dataset3) <- rownames(cpg_look_up_old_atlas_ave_plaque_val)


load("plaque_signature_63.Rdata")


plaque_z_scores3 <- z_scores_plaque_dataset3[, "Plaques", drop = FALSE]

random_means_diff3 <- replicate(1000, {
  random_cpgs <- sample(rownames(z_scores_plaque_dataset3), 63, replace = FALSE)
  mean(plaque_z_scores3[random_cpgs, ], na.rm = TRUE)
})

random_means_diff_val3 <- replicate(10000, {
  random_cpgs <- sample(diff_cpgs_plaque_val, 63, replace = FALSE)
  mean(plaque_z_scores3[random_cpgs, ], na.rm = TRUE)
})

random_means_df3 <- data.frame(mean_z_score = random_means_diff3)
random_means_diff_val_df3 <- data.frame(mean_z_score = random_means_diff_val3)

selected_63_mean3 <- mean(plaque_z_scores3[plaque_signature_63, ], na.rm = TRUE)

p_value_random_3 <- (sum(random_means_diff3 <= selected_63_mean3) + 1) / (1000 + 1)
p_value_diff_cpgs_3 <- (sum(random_means_diff_val_df3 <= selected_63_mean3) + 1) / (1000 + 1) # p=0.461

Fig_1B_3 = ggplot() +
  geom_density(data = random_means_df3, aes(x = mean_z_score), 
               fill = "skyblue", color = "black", alpha = 0.7) +
  geom_density(data = random_means_diff_val_df3, aes(x = mean_z_score), 
               fill = "orange", color = "black", alpha = 0.5) +
  geom_vline(aes(xintercept = selected_63_mean3), color = "red", linetype = "dashed", size = 1) +
  labs(title = "Carotid validation", 
       x = "Mean Z-Score",
       y = "Frequency") +
  theme_classic()  +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_blank(),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 13, hjust = 0.5),
        strip.text = element_text(size = 13)) +
  annotate("text", x = min(random_means_df3), y = 3, label = paste("p<0.001"), 
           color = "black", size = 4, vjust = -0.5, hjust = 0) +
  annotate("text", x = -2.5, y = 3, label = paste("p=0.461"), 
           color = "black", size = 4, vjust = -0.5, hjust = 0)



group <- ifelse(colnames(cpg_look_up_old_atlas_ave_plaque_aortic) == "Plaques", "Plaques", "Other_Cell_Types")

design <- model.matrix(~ 0 + factor(group))
colnames(design) <- levels(factor(group))

fit <- lmFit(cpg_look_up_old_atlas_ave_plaque_aortic, design)
contrast_matrix <- makeContrasts(Plaques - Other_Cell_Types, levels=design)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract the top differentially methylated CpGs (sorted by p-value)
results_plaque_aortic <- topTable(fit2, adjust.method = "fdr", sort.by = "P", number = Inf)
results_plaque_aortic$Name <- rownames(results_plaque_aortic)

diff_cpgs_plaque_aortic = results_plaque_aortic$Name[results_plaque_aortic$P.Value < 0.05 & results_plaque_aortic$logFC < 0]



#### Z-scores

calculate_z_scores <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# n= 348,957 CpGs
z_scores_plaque_dataset4 <- as.data.frame(t(apply(cpg_look_up_old_atlas_ave_plaque_aortic, 1, calculate_z_scores)))
rownames(z_scores_plaque_dataset4) <- rownames(cpg_look_up_old_atlas_ave_plaque_aortic)


load("plaque_signature_63.Rdata")


plaque_z_scores4 <- z_scores_plaque_dataset4[, "Plaques", drop = FALSE]

random_means_diff4 <- replicate(1000, {
  random_cpgs <- sample(rownames(z_scores_plaque_dataset4), 63, replace = FALSE)
  mean(plaque_z_scores4[random_cpgs, ], na.rm = TRUE)
})

random_means_diff_aortic4 <- replicate(1000, {
  random_cpgs <- sample(diff_cpgs_plaque_aortic, 63, replace = FALSE)
  mean(plaque_z_scores4[random_cpgs, ], na.rm = TRUE)
})

random_means_df4 <- data.frame(mean_z_score = random_means_diff4)
random_means_diff_aortic_df4 <- data.frame(mean_z_score = random_means_diff_aortic4)

selected_63_mean4 <- mean(plaque_z_scores4[plaque_signature_63, ], na.rm = TRUE)

p_value_random_4 <- (sum(random_means_diff4 <= selected_63_mean4) + 1) / (1000 + 1)
p_value_diff_cpgs_4 <- (sum(random_means_diff_aortic_df4 <= selected_63_mean4) + 1) / (1000 + 1)

Fig_1B_4 = ggplot() +
  geom_density(data = random_means_df4, aes(x = mean_z_score), 
               fill = "skyblue", color = "black", alpha = 0.7) +
  geom_density(data = random_means_diff_aortic_df4, aes(x = mean_z_score), 
               fill = "orange", color = "black", alpha = 0.5) +
  geom_vline(aes(xintercept = selected_63_mean4), color = "red", linetype = "dashed", size = 1) +
  labs(title = "Aortic advanced validation", 
       x = "Mean Z-Score",
       y = "Frequency") +
  theme_classic()  +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_blank(),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 13, hjust = 0.5),
        strip.text = element_text(size = 13)) +
  annotate("text", x = min(random_means_df4), y = 3, label = paste("p<0.001"), 
           color = "black", size = 4, vjust = -0.5, hjust = 0) +
  annotate("text", x = max(random_means_diff_aortic_df4), y = 3, label = paste("p<0.001"), 
           color = "black", size = 4, vjust = -0.5, hjust = 0)



group <- ifelse(colnames(cpg_look_up_old_atlas_ave_plaque_aortic_lesion) == "Plaques", "Plaques", "Other_Cell_Types")

design <- model.matrix(~ 0 + factor(group))
colnames(design) <- levels(factor(group))

fit <- lmFit(cpg_look_up_old_atlas_ave_plaque_aortic_lesion, design)
contrast_matrix <- makeContrasts(Plaques - Other_Cell_Types, levels=design)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract the top differentially methylated CpGs (sorted by p-value)
results_plaque_aortic_lesion <- topTable(fit2, adjust.method = "fdr", sort.by = "P", number = Inf)
results_plaque_aortic_lesion$Name <- rownames(results_plaque_aortic_lesion)

diff_cpgs_plaque_aortic_lesion = results_plaque_aortic_lesion$Name[results_plaque_aortic_lesion$P.Value < 0.05 & results_plaque_aortic_lesion$logFC < 0]



#### Z-scores

calculate_z_scores <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# n= 348,957 CpGs
z_scores_plaque_dataset5 <- as.data.frame(t(apply(cpg_look_up_old_atlas_ave_plaque_aortic_lesion, 1, calculate_z_scores)))
rownames(z_scores_plaque_dataset5) <- rownames(cpg_look_up_old_atlas_ave_plaque_aortic_lesion)


load("plaque_signature_63.Rdata")


plaque_z_scores5 <- z_scores_plaque_dataset5[, "Plaques", drop = FALSE]

random_means_diff5 <- replicate(1000, {
  random_cpgs <- sample(rownames(z_scores_plaque_dataset5), 63, replace = FALSE)
  mean(plaque_z_scores5[random_cpgs, ], na.rm = TRUE)
})

random_means_diff_aortic_lesion5 <- replicate(1000, {
  random_cpgs <- sample(diff_cpgs_plaque_aortic_lesion, 63, replace = FALSE)
  mean(plaque_z_scores5[random_cpgs, ], na.rm = TRUE)
})

random_means_df5 <- data.frame(mean_z_score = random_means_diff5)
random_means_diff_aortic_lesion_df5 <- data.frame(mean_z_score = random_means_diff_aortic_lesion5)

selected_63_mean5 <- mean(plaque_z_scores5[plaque_signature_63, ], na.rm = TRUE)

p_value_random_5 <- (sum(random_means_diff5 <= selected_63_mean5) + 1) / (1000 + 1)
p_value_diff_cpgs_5 <- (sum(random_means_diff_aortic_lesion_df5 <= selected_63_mean5) + 1) / (1000 + 1)


Fig_1B_5 = ggplot() +
  geom_density(data = random_means_df5, aes(x = mean_z_score), 
               fill = "skyblue", color = "black", alpha = 0.7) +
  geom_density(data = random_means_diff_aortic_lesion_df5, aes(x = mean_z_score), 
               fill = "orange", color = "black", alpha = 0.5) +
  geom_vline(aes(xintercept = selected_63_mean5), color = "red", linetype = "dashed", size = 1) +
  labs(title = "Aortic early validation", 
       x = "Mean Z-Score",
       y = "Frequency") +
  theme_classic()  +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_blank(),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 13, hjust = 0.5),
        strip.text = element_text(size = 13))  +
  annotate("text", x = -0.7, y = 3, label = paste("p<0.001"), 
           color = "black", size = 4, vjust = -0.5, hjust = 0) +
  annotate("text", x = max(random_means_diff_aortic_lesion_df5), y = 3, label = paste("p<0.001"), 
           color = "black", size = 4, vjust = -0.5, hjust = 0)



# Figure 1F

common_cpgs <- Reduce(intersect, list(
  rownames(cpg_look_up_old_atlas_ave_plaque),
  rownames(cpg_selection_carotid_rep),
  rownames(cpg_selection_carotid_val),
  rownames(cpg_selection_aortic_plaque),
  rownames(cpg_selection_aortic_lesion)
))

cpg_look_up_old_atlas_ave_plaque_common = cpg_look_up_old_atlas_ave_plaque[match(common_cpgs, rownames(cpg_look_up_old_atlas_ave_plaque)),]
cpg_selection_carotid_rep_common = cpg_selection_carotid_rep[match(common_cpgs, rownames(cpg_selection_carotid_rep)),]
cpg_selection_carotid_val_common = cpg_selection_carotid_val[match(common_cpgs, rownames(cpg_selection_carotid_val)),]
cpg_selection_aortic_plaque_common = cpg_selection_aortic_plaque[match(common_cpgs, rownames(cpg_selection_aortic_plaque)),]
cpg_selection_aortic_lesion_common = cpg_selection_aortic_lesion[match(common_cpgs, rownames(cpg_selection_aortic_lesion)),]

cpg_look_up_old_atlas_ave_plaque_common$Carotid_plaques = cpg_look_up_old_atlas_ave_plaque_common$Plaque
cpg_look_up_old_atlas_ave_plaque_common$Carotid_AE_validation = cpg_selection_carotid_rep_common$Plaque
cpg_look_up_old_atlas_ave_plaque_common$Carotid_validation = cpg_selection_carotid_val_common$Plaque
cpg_look_up_old_atlas_ave_plaque_common$Aortic_advanced_validation = cpg_selection_aortic_plaque_common$Plaque
cpg_look_up_old_atlas_ave_plaque_common$Aortic_early_validation = cpg_selection_aortic_lesion_common$Plaque


master_df_cpg_look_up_old_atlas_ave_plaque = cpg_look_up_old_atlas_ave_plaque_common %>%
  dplyr::select(Carotid_plaques, Carotid_AE_validation, Carotid_validation, Aortic_advanced_validation, Aortic_early_validation, Monocytes, Neutrophils, "B cells", "NK cells", "CD8T cells", "CD4T cells", "Erythrocyte progenitors", "Lung epithelial cells", "Pancreatic acinar cells", "Pancreatic beta cells", "Pancreatic duct cells", "Colon epithelial cells", "Keratinocytes", "Mammary epithelial cells", Hepatocytes, "Dermal fibroblasts", "Mammary fibroblasts", "Ileum fibroblasts", Chondrocytes, "Cortical neurons", Adipocytes, "Vascular ECs", "Mammary ECs", "Left atrium", "Left ventricle", "Vascular SMCs") %>%
  rename_all(~ str_replace_all(., "_", " "))

filtered_df <- master_df_cpg_look_up_old_atlas_ave_plaque %>%
  filter(rownames(.) %in% plaque_signature_63) %>%
  arrange(match(rownames(.), plaque_signature_63))

filtered_df$cpgs = rownames(filtered_df)

mean_subtracted_list <- sapply(filtered_df, function(x) 1 - mean(x, na.rm = TRUE))

mean_subtracted_list <- as.list(mean_subtracted_list)


# Melt the data for plotting
melted_data <- melt(filtered_df, id.vars = "cpgs", variable.name = "Cell", value.name = "Methylation")

melted_data <- melted_data %>%
  mutate(Group = case_when(Cell %in% c("Carotid plaques", "Carotid AE validation", "Carotid validation", 
                                       "Aortic advanced validation", "Aortic early validation") ~ "Plaques", TRUE ~ "Cell types"),
         Group = factor(Group, levels = c("Plaques", "Cell types")))

1-mean(melted_data$Methylation[melted_data$Cell %in% "Carotid plaques"])
1-mean(melted_data$Methylation[melted_data$Cell %in% "Carotid AE validation"])
1-mean(melted_data$Methylation[melted_data$Cell %in% "Carotid validation"])
1-mean(melted_data$Methylation[melted_data$Cell %in% "Aortic advanced validation"])
1-mean(melted_data$Methylation[melted_data$Cell %in% "Aortic early validation"])

1 - mean(melted_data$Methylation[melted_data$Cell %in% 
                                   c("Carotid plaques", "Carotid AE validation", "Carotid validation", 
                                     "Aortic advanced validation", "Aortic early validation")], na.rm = TRUE)

1 - mean(melted_data$Methylation[!melted_data$Cell %in% 
                                   c("Carotid plaques", "Carotid AE validation", "Carotid validation", 
                                     "Aortic advanced validation", "Aortic early validation")], na.rm = TRUE)

# Create the boxplot
ggplot(melted_data, aes(x = Cell, y = 1 - Methylation, fill = Group)) +
  geom_boxplot(na.rm = TRUE) +
  labs(x = NULL, y = "Proportion of unmethylated fragments", title = "Plaque signature (63 CpGs)") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 13, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5),
        strip.text = element_text(size = 13)) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(labels = scales::percent_format(scale = 100)) +
  scale_x_discrete(labels = function(x) str_replace_all(x, "_", " ")) +
  scale_fill_manual(values = c("Plaques" = "red", "Cell types" = "steelblue")) +
  annotate("text", x = 10, y = 0.85, label = "p<0.001", size = 4.5) 

#save(melted_data, file = "melted_data.Rdata")


plaque_methylation <- melted_data$Methylation[melted_data$Cell %in% 
                                                c("Carotid plaques", "Carotid AE validation", "Carotid validation", 
                                                  "Aortic advanced validation", "Aortic early validation")]

# Extract methylation values for all other cell types
non_plaque_methylation <- melted_data$Methylation[!melted_data$Cell %in% 
                                                    c("Carotid plaques", "Carotid AE validation", "Carotid validation", 
                                                      "Aortic advanced validation", "Aortic early validation")]




############################# Figure 2 ############################

# Figure 2B

cpg_look_up_old_atlas_ave_plaque_hypo = cpg_look_up_old_atlas_ave_plaque[rownames(cpg_look_up_old_atlas_ave_plaque) %in% plaque_signature_63,]

cpg_look_up_old_atlas_ave_plaque_diff_plaque = cpg_look_up_old_atlas_ave_plaque_hypo[,c("Plaques", "Vascular SMCs", "Vascular ECs", "Monocytes", "Neutrophils","B cells", "CD8T cells", "NK cells", "Erythrocyte progenitors")]
cpg_look_up_old_atlas_ave_plaque_diff_plaque = cpg_look_up_old_atlas_ave_plaque_diff_plaque[row_order, ]


legend_breaks <- seq(0, 1, by = 0.1)  
legend_labels <- paste0(legend_breaks * 100, "%")

colnames(cpg_look_up_old_atlas_ave_plaque_diff_plaque) <- sub("Erythrocyte progenitors", "Ery progenitors", colnames(cpg_look_up_old_atlas_ave_plaque_diff_plaque))

p = pheatmap(1-cpg_look_up_old_atlas_ave_plaque_diff_plaque, angle_col = 45, fontsize = 13, show_rownames = F, 
             annotation_names_row = F, color = colorRampPalette(rev(brewer.pal(9, "PuBu")))(100)[80:5], 
             cluster_cols = F, cluster_rows = T, fontsize_col =  13, 
             cutree_rows = 3,
             #scale = "row",
             legend_breaks = legend_breaks, 
             legend_labels = legend_labels, width = 10,  height = 10)



# Figure 2C

cpg_look_up_old_atlas_ave_plaque_diff_smc = cpg_look_up_old_atlas_ave_plaque_diff_plaque[rownames(cpg_look_up_old_atlas_ave_plaque_diff_plaque) %in% significant_cpgs_SMCs2,!colnames(cpg_look_up_old_atlas_ave_plaque_diff_plaque) %in% "Plaques"]

cpg_look_up_old_atlas_ave_plaque_diff_smc$cpgs = rownames(cpg_look_up_old_atlas_ave_plaque_diff_smc)

# Melt the data for plotting
melted_data <- melt(cpg_look_up_old_atlas_ave_plaque_diff_smc, id.vars = "cpgs", variable.name = "Cell", value.name = "Methylation")

vascular_smc_label <- "Vascular SMCs"
p_value <- t.test(
  (1 - melted_data$Methylation)[melted_data$Cell == vascular_smc_label],  # Vascular SMCs
  (1 - melted_data$Methylation)[melted_data$Cell != vascular_smc_label]   # Other cells
)$p.value

# Format the p-value for annotation
p_value_label <- paste0("p<0.001")

levels(melted_data$Cell) <- sub("Erythrocyte progenitors", "Ery progenitors", levels(melted_data$Cell))

melted_data <- melted_data %>%
  mutate(Group = case_when(Cell %in% "Vascular SMCs" ~ "Vascular SMCs", TRUE ~ "Cell types"),
         Group = factor(Group, levels = c("Vascular SMCs", "Cell types")))

Fig_2B2 = ggplot(melted_data, aes(x = Cell, y = 1 - Methylation, fill = Group)) +
  geom_boxplot(na.rm = TRUE
               #fill = "steelblue",outlier.shape = NA, alpha = 0.7, 
  ) +  # Boxplot without outliers
  labs(x = NULL, y = "Proportion of unmethylated fragments", title = "SMC-specific plaque signature (12 CpGs)") +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 13),
    axis.title.x = element_text(size = 13),
    axis.title.y = element_text(size = 13),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    plot.title = element_text(size = 14, hjust = 0.5),
    strip.text = element_text(size = 13)
  ) +
  scale_fill_manual(values = c("Vascular SMCs" = "red", "Cell types" = "steelblue")) +
  coord_cartesian(ylim = c(0, 0.6)) +
  scale_y_continuous(labels = scales::percent_format(scale = 100)) +
  scale_x_discrete(labels = function(x) str_replace_all(x, "_", " ")) +
  annotate("text", x = 4.5, y = 0.55, label = p_value_label, size = 4.5) +
  guides(fill = "none") 


# Figure 2D

diff_gene_expr <- function(rna_data, col_data, meta_rna, cpg) {
  # Dynamically create the design formula based on the passed CpG
  formula <- as.formula(paste("~", cpg))
  
  # Create DESeq dataset
  dds <- DESeqDataSetFromMatrix(countData = rna_data,
                                colData = col_data,
                                design = formula)
  
  # Run DESeq2
  dds_sex <- DESeq(dds)
  res_sex <- results(dds_sex)
  
  # Normalize the count data
  bulk_rna_plaque_ae_norm <- counts(dds_sex, normalized = TRUE)
  
  # Order results by p-value
  resOrdered_sex <- res_sex[order(res_sex$pvalue), ]
  
  # Add gene annotations from meta_rna
  resOrdered_sex$SYMBOL <- meta_rna$SYMBOL[match(rownames(resOrdered_sex), meta_rna$ensemble_id)]
  resOrdered_sex$chr <- meta_rna$chr[match(rownames(resOrdered_sex), meta_rna$ensemble_id)]
  
  # Report counts of significant genes
  cat("Significant genes with p-value < 0.05:", 
      length(unique(resOrdered_sex$SYMBOL[resOrdered_sex$pvalue < 0.05])), "\n")
  cat("Significant genes with adjusted p-value < 0.05:", 
      length(unique(resOrdered_sex$SYMBOL[resOrdered_sex$padj < 0.05])), "\n")
  
  # Filter significant genes based on custom thresholds
  res_sex_sig <- resOrdered_sex[resOrdered_sex$pvalue < 0.001 & resOrdered_sex$log2FoldChange < -2, ]
  
  # Convert to data frame for easier manipulation
  resOrdered_sex_dat <- as.data.frame(resOrdered_sex)
  
  # Extract unique significant genes and corresponding statistics
  significant_genes_stats <- resOrdered_sex_dat %>%
    filter(pvalue < 0.001 & resOrdered_sex$log2FoldChange < -2) %>%
    select(SYMBOL, chr, log2FoldChange, pvalue, padj)
  
  # Print counts of significant genes with stricter thresholds
  cat("Significant genes with stricter thresholds (log2FoldChange < -2 & p-value < 0.001):", 
      nrow(significant_genes_stats), "\n")
  
  # Return both significant genes and their statistics
  result <- list(
    significant_genes = unique(significant_genes_stats$SYMBOL),
    statistics = significant_genes_stats
  )
  
  return(result)
}


all_results <- list()  

for (cpg in significant_cpgs_SMCs2) {
  cat("\nRunning analysis for CpG:", cpg, "\n")
  result <- diff_gene_expr(quantile.normalized_sex_chr_mg, AEDB.CEA_bulk_mg, meta_rna_plaque_sex_chr, cpg)
  all_results[[cpg]] <- result
}

all_results_smcs_63 = all_results
save(all_results_smcs_63, file = "all_results_smcs_63.Rdata")

#save(all_results_smcs, file = "all_results_smcs.Rdata")


# Supplemental Table 
all_statistics_smc_63 <- do.call(rbind, lapply(names(all_results_smcs_63), function(cpg) {
  data <- all_results_smcs_63[[cpg]]$statistics
  data$CpG <- cpg  # Add CpG column for context
  return(data)
}))

write.xlsx(all_statistics_smc_63, "all_statistics_smc_63.xlsx")
#write.xlsx(all_statistics_smc, "all_statistics_smc.xlsx")


all_results_smcs[[1]]$significant_genes
all_results_smcs[[1]]$statistics



# 98
significant_genes_SMCs2_63 = unique(unlist(lapply(all_results_smcs_63, function(x) x$significant_genes)))
#save(significant_genes_SMCs2_63, file = "significant_genes_SMCs2_63.Rdata")


significant_genes_SMCs_go <- enrichGO(gene= unique(significant_genes_SMCs2_63),
                                      OrgDb= org.Hs.eg.db,
                                      keyType = "SYMBOL",
                                      ont= "ALL",
                                      universe= unique(meta_rna_plaque_sex_chr$SYMBOL))

significant_genes_SMCs_go = readRDS("/home/tims68/Documents/Projects/Plaque_biomarker_study/Repeated_analysis/significant_genes_SMCs_go.rds")

significant_genes_SMCs_go@result$Description[significant_genes_SMCs_go@result$Description == "regulation of cellular response to growth factor stimulus"] <- "cellular response to growth factor stimulus"

dotplot(significant_genes_SMCs_go, font.size = 12) +
  scale_colour_gradient(low="orange", high="purple"
                        #,breaks = c(0.005, 0.02), 
                        #labels = c("0.005", "0.02")
  ) + 
  scale_size(range=c(5,10), breaks = seq(0, 16,4)) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        title = element_text(size = 14)) 



# Figure 2E

seuset$Sex[which(seuset$Sex=="male")]<-"Male"
seuset$Sex[which(seuset$Sex=="female")]<-"Female"

seuset$clusters_ct<-seuset@active.ident
seuset$clusters_ct<-as.character(seuset$clusters_ct)
seuset$clusters_ct[grep('KIT',seuset$clusters_ct)]<-"Mast Cells"
seuset$clusters_ct[grep("CD68\\+CD4\\+",seuset$clusters_ct)]<-"Monocytes"
seuset$clusters_ct[grep("CD68\\+ABCA",seuset$clusters_ct)]<-"CD68+ Macrophages"
seuset$clusters_ct[grep("CD68\\+IL18",seuset$clusters_ct)]<-"CD68+ Macrophages"
seuset$clusters_ct[grep("CD68\\+CASP1",seuset$clusters_ct)]<-"CD68+ Macrophages"
seuset$clusters_ct[grep("CD68\\+CD1C",seuset$clusters_ct)]<-"Dendritic Cells"
seuset$clusters_ct[grep("ACTA2\\+",seuset$clusters_ct)]<-"ACTA2+ SMCs"
seuset$clusters_ct[grep("CD3\\+CD56\\+",seuset$clusters_ct)]<-"NK-Cells"
seuset$clusters_ct[grep("CD34\\+ Endothelial Cells II",seuset$clusters_ct)]<-"CD34+ ECs II"
seuset$clusters_ct[grep("CD34\\+ Endothelial Cells I",seuset$clusters_ct)]<-"CD34+ ECs I"
seuset$clusters_ct[grep("CD3\\+",seuset$clusters_ct)]<-"T-Cells"
seuset$clusters_ct[grep("FOXP3\\+",seuset$clusters_ct)]<-"T-Cells"
seuset$clusters_ct[grep("CD79A",seuset$clusters_ct)]<-"Memory B-Cells"
seuset$clusters_ct[grep("CD79",seuset$clusters_ct)]<-"Plasma B-Cells"
seuset$clusters_ct<-factor(seuset$clusters_ct,levels=rev(c("Dendritic Cells",
                                                           "Plasma B-Cells", "Mast Cells", "Monocytes","CD68+ Macrophages","NK-Cells","Memory B-Cells","T-Cells","CD34+ ECs I","CD34+ ECs II", "ACTA2+ SMCs")))

DimPlot(seuset,label=TRUE,label.size = 4,group.by="clusters_ct", repel = T)+
  labs(title = NULL, y = "UMAP_2", x = "UMAP_1", fill = NULL) +
  theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 10),
        title = element_text(size = 12),
        legend.position = 'none') +
  NoLegend() 


# Figure 2F

seuset$Sex[which(seuset$Sex=="male")]<-"Male"
seuset$Sex[which(seuset$Sex=="female")]<-"Female"

seuset$clusters_ct<-seuset@active.ident
seuset$clusters_ct<-as.character(seuset$clusters_ct)
seuset$clusters_ct[grep('KIT',seuset$clusters_ct)]<-"Mast Cells"
seuset$clusters_ct[grep("CD68\\+CD4\\+",seuset$clusters_ct)]<-"Monocytes"
seuset$clusters_ct[grep("CD68\\+ABCA",seuset$clusters_ct)]<-"Foam Cells"
seuset$clusters_ct[grep("CD68\\+IL18",seuset$clusters_ct)]<-"Res Macrophages"
seuset$clusters_ct[grep("CD68\\+CASP1",seuset$clusters_ct)]<-"Inflam Macrophages"
seuset$clusters_ct[grep("CD68\\+CD1C",seuset$clusters_ct)]<-"Dendritic Cells"
seuset$clusters_ct[grep("ACTA2\\+",seuset$clusters_ct)]<-"SMCs"
seuset$clusters_ct[grep("CD3\\+CD56\\+",seuset$clusters_ct)]<-"NK-Cells"
seuset$clusters_ct[grep("CD34\\+ Endothelial Cells II",seuset$clusters_ct)]<-"ECs II"
seuset$clusters_ct[grep("CD34\\+ Endothelial Cells I",seuset$clusters_ct)]<-"ECs I"
seuset$clusters_ct[grep("CD3\\+",seuset$clusters_ct)]<-"T-Cells"
seuset$clusters_ct[grep("FOXP3\\+",seuset$clusters_ct)]<-"T-Cells"
seuset$clusters_ct[grep("CD79A",seuset$clusters_ct)]<-"Memory B-Cells"
seuset$clusters_ct[grep("CD79",seuset$clusters_ct)]<-"Plasma B-Cells"
seuset$clusters_ct<-factor(seuset$clusters_ct,levels=c("SMCs","ECs I","ECs II", "Foam Cells","Res Macrophages","Inflam Macrophages","Dendritic Cells","Monocytes","T-Cells","NK-Cells","Memory B-Cells",
                                                       "Plasma B-Cells", "Mast Cells"))


seuset_score <- AddModuleScore(
  object = seuset,assay = "RNA",
  features = list(significant_genes_SMCs2_63),
  ctrl = 5,
  name = "genes_cpg_")

VlnPlot(seuset_score, features=c("genes_cpg_1"), group.by = "clusters_ct", pt.size=0) + 
  theme_classic(base_size = 14, base_family = "sans") +
  labs(title = NULL, y = "Module Score", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 11, angle = 45, hjust = 1), 
        axis.text.y = element_text(size = 13), 
        axis.title.x = element_text(size = 13),  
        axis.title.y = element_text(size = 13),  
        legend.title = element_text(size = 14),  
        legend.text = element_text(size = 13),  
        plot.title = element_text(size = 14, hjust = 0.5),  
        legend.position = 'none')




############################# Figure 3 ############################

# Figure 3A

clin_uco_flt_lab$Conclusion[clin_uco_flt_lab$`cfDNA.(ng/ml.plasma)` == min(clin_uco_flt_lab$`cfDNA.(ng/ml.plasma)`)]
clin_uco_flt_lab$Conclusion[clin_uco_flt_lab$`cfDNA.(ng/ml.plasma)` == max(clin_uco_flt_lab$`cfDNA.(ng/ml.plasma)`)]


plot(density(clin_uco_flt_lab$`cfDNA.(ng/ml.plasma)`, na.rm = TRUE), 
     main = "Density of cfDNA (ng/ml plasma)", xlab = "cfDNA", col = "blue")

# p = 0.028
combined_test <- t.test(`cfDNA.(ng/ml.plasma)` ~ Combined_Group, data = clin_uco_flt_lab)


# change all below to annotate_text.
Fig_4A = ggplot(data = clin_uco_flt_lab, 
                aes(x = Combined_Group, y = `cfDNA.(ng/ml.plasma)`, fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "cfDNA (ng/ml plasma)", x = NULL, fill = "Group") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        legend.title = element_text(size = 15),
        legend.text = element_text(size = 14),
        title = element_text(size = 14),
        strip.text = element_text(size = 10),
        legend.position = 'none') + 
  #scale_color_manual(values = get_palette("npg",5)[c(1,4,3)]) +  
  scale_fill_manual(values = get_palette("npg",7)[c(6,3)]) +
  annotate("text", x = 1.5, y = 65,  
           label = paste("p =", signif(combined_p_value, 2)),
           size = 4.2, hjust = 0.5)  


# Figure 3B

deconv_bulk_nat_plaque_63_plot <- deconv_bulk_nat_plaque_63_plot %>%
  mutate(Cells_grouped = case_when(
    Cells %in% c("T cells", "B cells") ~ "Lymphocytes",
    Cells %in% c("Monocytes", "Granulocytes", "NK cells", "Erythrocyte progenitors", 
                 "Hepatocytes", "Endothelial cells", "Cardiomyocytes", "Plaques") ~ Cells,
    TRUE ~ "Other"
  ))


mean_proportions <- deconv_bulk_nat_plaque_63_plot %>%
  group_by(Cells_grouped) %>%
  summarize(Mean_Proportion = mean(Proportion, na.rm = TRUE)) %>%
  arrange(desc(Mean_Proportion))

deconv_bulk_nat_plaque_63_plot$Cells_grouped <- factor(deconv_bulk_nat_plaque_63_plot$Cells_grouped, 
                                                       levels = mean_proportions$Cells_grouped)

Fig_4B = ggplot(data = deconv_bulk_nat_plaque_63_plot, aes(x = Cells_grouped, y = Proportion)) +
  geom_boxplot(outlier.size = 1, fill = "skyblue") +  # Set the color directly in geom_boxplot
  theme_classic() +
  labs(title = NULL, y = "Cell type origin of cfDNA ", x = NULL) +
  theme(axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14),
        strip.text = element_text(size = 10)) + 
  scale_y_continuous(labels = scales::percent_format(scale = 1)) 


# Figure 3C

deconv_bulk_plaque = deconv_bulk_nat_plaque_63_plot[deconv_bulk_nat_plaque_63_plot$Cells %in% "Plaques",]
summary(deconv_bulk_plaque$Proportion[deconv_bulk_plaque$Combined_Group == "CAD"])

summary(deconv_bulk_plaque$Proportion)

mean(deconv_bulk_plaque$Proportion[deconv_bulk_plaque$Conclusion %in% "3-vessel CAD"])
mean(deconv_bulk_plaque$Proportion[deconv_bulk_plaque$Conclusion %in% c("1-vessel CAD","3-vessel CAD")])
mean(deconv_bulk_plaque$Proportion[deconv_bulk_plaque$Conclusion %in% "No CAD"])

summary(deconv_bulk_plaque$Proportion[deconv_bulk_plaque$Conclusion %in% c("1-vessel CAD","3-vessel CAD")])

# Plaque

plot(density(deconv_bulk_plaque$Proportion, na.rm = TRUE), 
     main = "Plaque cfDNA", xlab = "cfDNA", col = "blue")


# p = 0.002
combined_test_plaque = t.test(Proportion~ Combined_Group, data = deconv_bulk_plaque)
combined_p_value_plaque <- combined_test_plaque$p.value


Fig_4C = ggplot(data = deconv_bulk_nat_plaque_63_plot[deconv_bulk_nat_plaque_63_plot$Cells %in% "Plaques",], 
                aes(x = Combined_Group, y = Proportion, fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of cfDNA from plaque", x = NULL, fill = "Group") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        title = element_text(size = 14),
        strip.text = element_text(size = 10),
        legend.position = 'none') + 
  scale_y_continuous(labels = percent_format(scale = 1)) +
  scale_fill_manual(values = get_palette("npg",7)[c(6,3)]) +
  geom_text(data = deconv_bulk_plaque, 
            aes(x = 1.5, y = 4.5, label = paste("p =", signif(combined_p_value_plaque, 2))),
            size = 4, hjust = 0.5)
#stat_compare_means(comparisons = my_comparisons, method = "t.test")

ggsave("Final figures/Fig.4/Fig_4C.pdf", plot = Fig_4C, width = 5, height = 4, units = "in", dpi = 300)



# Figure 3D

my_comparisons <- list(c("1-vessel CAD", "No CAD"), c("3-vessel CAD", "1-vessel CAD"),
                       c("3-vessel CAD", "No CAD"))

Fig_4D = ggplot(data = deconv_bulk_nat_plaque_63_plot[deconv_bulk_nat_plaque_63_plot$Cells %in% "Plaques",], 
                aes(x = Conclusion, y = Proportion, fill = Conclusion)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of cfDNA from plaque", x = NULL, fill = "Group") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        title = element_text(size = 14),
        strip.text = element_text(size = 10),
        legend.position = 'none') + 
  scale_y_continuous(labels = percent_format(scale = 1)) +
  scale_fill_manual(values = get_palette("npg",5)[c(1,4,3)]) +
  stat_compare_means(comparisons = my_comparisons, method = "t.test")

ggsave("Final figures/Fig.4/Fig_4D.pdf", plot = Fig_4D, width = 5, height = 4, units = "in", dpi = 300)



# Figure 3E

deconv_bulk_cardiomyocytes = deconv_bulk_nat_plaque_63_plot[deconv_bulk_nat_plaque_63_plot$Cells %in% "Cardiomyocytes",]

summary(deconv_bulk_cardiomyocytes$Proportion)

mean(deconv_bulk_cardiomyocytes$Proportion[deconv_bulk_cardiomyocytes$Conclusion %in% "3-vessel CAD"])
mean(deconv_bulk_cardiomyocytes$Proportion[deconv_bulk_cardiomyocytes$Conclusion %in% c("1-vessel CAD","3-vessel CAD")])
mean(deconv_bulk_cardiomyocytes$Proportion[deconv_bulk_cardiomyocytes$Conclusion %in% "No CAD"])

summary(deconv_bulk_cardiomyocytes$Proportion[deconv_bulk_cardiomyocytes$Conclusion %in% c("1-vessel CAD","3-vessel CAD")])


combined_test_cardio = t.test(Proportion~ Combined_Group, data = deconv_bulk_cardiomyocytes)
combined_p_value_cardio <- combined_test_cardio$p.value

deconv_bulk_cardiomyocytes[deconv_bulk_cardiomyocytes$Proportion>5,]


Fig_4E = ggplot(data = deconv_bulk_nat_plaque_63_plot[deconv_bulk_nat_plaque_63_plot$Cells %in% "Cardiomyocytes",], 
                aes(x = Combined_Group, y = Proportion, fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of cfDNA from cardiomyocytes", x = NULL, fill = "Group") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        title = element_text(size = 14),
        strip.text = element_text(size = 10),
        legend.position = 'none') + 
  scale_y_continuous(labels = percent_format(scale = 1)) +
  scale_fill_manual(values = get_palette("npg",7)[c(6,3)]) +
  geom_text(data = deconv_bulk_plaque, 
            aes(x = 1.5, y = 6.5, label = paste("p =", signif(combined_p_value_cardio, 2))),
            size = 4, hjust = 0.5)


# Figure 3F


FAM101A = readRDS("betas_FAM101A_region.RDS")
rownames(FAM101A) <- paste0("cpg", 1:12)
FAM101A = FAM101A[,-(1:4)]
FAM101A  = data.frame(t(FAM101A))
FAM101A$STUDY_NUMBER = rownames(FAM101A)

load("/home/tims68/Documents/Projects/Plaque_biomarker_study/Repeated_analysis/clin_uco_flt_lab.Rdata")

clin_meta <- clin_uco_flt_lab[, c("STUDY_NUMBER", "Sex", "Conclusion", "Indication", "Combined_Group", "cfDNA.(ng/ml.plasma)")]

FAM101A_annotated <- merge(FAM101A, clin_meta, by = "STUDY_NUMBER", all.x = F)

FAM101A_annotated$Combined_Group

FAM101A_long <- pivot_longer(FAM101A_annotated,
                             cols = starts_with("cpg"),
                             names_to = "CpG",
                             values_to = "Methylation")

FAM101A_long$Methylation = 1 - (FAM101A_long$Methylation / 100)
FAM101A_long$Conclusion = factor(FAM101A_long$Conclusion, levels = c("3-vessel CAD", "1-vessel CAD", "No CAD"))


# mean meth on all cpgs 

mean_meth <- FAM101A_long %>%
  group_by(STUDY_NUMBER) %>%
  summarise(
    Mean_Methylation = mean(Methylation, na.rm = TRUE),
    Sex = first(Sex),
    Conclusion = first(Conclusion),
    Indication = first(Indication),
    Combined_Group = first(Combined_Group),
    cfDNA_conc = first(`cfDNA.(ng/ml.plasma)`))



#mean_meth$Mean_Methylation = 1-mean_meth$Mean_Methylation
mean_meth$Mean_Methylation2 = mean_meth$Mean_Methylation * mean_meth$cfDNA_conc


test_FAM101A_CAD = t.test(Mean_Methylation2~ Combined_Group, data = mean_meth)
# p = 0.064 (unmeth)
p_FAM101A_CAD <- test_FAM101A_CAD$p.value

FAM101A_conc_cad = ggplot(data =mean_meth, 
                          aes(x = Combined_Group, y = Mean_Methylation2, fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Unmethylated FAM101A (ng/ml plasma)", x = NULL, fill = "Group") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        title = element_text(size = 14),
        strip.text = element_text(size = 10),
        legend.position = 'none') + 
  #scale_y_continuous(labels = percent_format(scale = 1)) +
  scale_fill_manual(values = get_palette("npg",7)[c(6,3)]) +
  geom_text(data = mean_meth, 
            aes(x = 1.5, y = 6.5, label = paste("p =", signif(p_FAM101A_CAD, 2))),
            size = 4, hjust = 0.5)



############################# Figure 4 ############################


# Figure 4B


Tissue_ucorbio_beta <- melted_data_cg12633739 %>%
  filter(Cell %in% c(pbmc_cells, plaque_cells, heart_cells)) %>%
  mutate(
    Tissue = case_when(
      Cell %in% plaque_cells ~ "Plaque",
      Cell %in% pbmc_cells ~ "PBMCs",
      Cell %in% heart_cells ~ "Heart"
    ),
    Tissue = factor(Tissue, levels = c("PBMCs", "Heart", "Plaque")),
    Methylation = 1 - Methylation
  )

# Optional: calculate p-value between Plaque and PBMCs/Heart combined
pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = Tissue_ucorbio_beta)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


default_colors <- scales::hue_pal()(5)

# Plot
Fig_3A = ggplot(Tissue_ucorbio_beta, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = default_colors[c(1,4,2)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg12633739", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(values = default_colors[c(1,4,2)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  #scale_fill_manual(values = get_palette("npg", 5)[c(1,3)]) +
  guides(fill = "none") +
  annotate("text", x = 2, y = 0.8, label = p_value_label, size = 4.5)

ggsave("Final figures/Fig.3/CpG1_array.pdf", plot = Fig_3A, width = 4.5, height = 4, units = "in", dpi = 300)



# Figure 4C

Tissue_ucorbio_beta <- melted_data_cg24060527 %>%
  filter(Cell %in% c(pbmc_cells, plaque_cells, heart_cells)) %>%
  mutate(
    Tissue = case_when(
      Cell %in% plaque_cells ~ "Plaque",
      Cell %in% pbmc_cells ~ "PBMCs",
      Cell %in% heart_cells ~ "Heart"
    ),
    Tissue = factor(Tissue, levels = c("PBMCs", "Heart", "Plaque")),
    Methylation = 1 - Methylation
  )

# Optional: calculate p-value between Plaque and PBMCs/Heart combined
pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = Tissue_ucorbio_beta)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


default_colors <- scales::hue_pal()(5)

# Plot
Fig_3B = ggplot(Tissue_ucorbio_beta, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = default_colors[c(1,4,2)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg24060527", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(values = default_colors[c(1,4,2)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  #scale_fill_manual(values = get_palette("npg", 5)[c(1,3)]) +
  guides(fill = "none") +
  annotate("text", x = 2, y = 0.8, label = p_value_label, size = 4.5)

ggsave("Final figures/Fig.3/CpG2_array.pdf", plot = Fig_3B, width = 4.5, height = 4, units = "in", dpi = 300)


# Figure 4D

Tissue_ucorbio_beta <- melted_data_cg10604646 %>%
  filter(Cell %in% c(pbmc_cells, plaque_cells, heart_cells)) %>%
  mutate(
    Tissue = case_when(
      Cell %in% plaque_cells ~ "Plaque",
      Cell %in% pbmc_cells ~ "PBMCs",
      Cell %in% heart_cells ~ "Heart"
    ),
    Tissue = factor(Tissue, levels = c("PBMCs", "Heart", "Plaque")),
    Methylation = 1 - Methylation
  )

# Optional: calculate p-value between Plaque and PBMCs/Heart combined
pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = Tissue_ucorbio_beta)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


default_colors <- scales::hue_pal()(5)

# Plot
Fig_3C = ggplot(Tissue_ucorbio_beta, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = default_colors[c(1,4,2)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg10604646", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(values = default_colors[c(1,4,2)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  #scale_fill_manual(values = get_palette("npg", 5)[c(1,3)]) +
  guides(fill = "none") +
  annotate("text", x = 2, y = 0.8, label = p_value_label, size = 4.5)

ggsave("Final figures/Fig.3/CpG3_array.pdf", plot = Fig_3C, width = 4.5, height = 4, units = "in", dpi = 300)



# Figure 4E

plaque_label <- "Plaque"
p_value <- t.test(
  Tissue_ucorbio_beta$Methylation[Tissue_ucorbio_beta$Tissue == plaque_label],  # Vascular SMCs
  Tissue_ucorbio_beta$Methylation[Tissue_ucorbio_beta$Tissue != plaque_label]   # Other cells
)$p.value

p_value_label <- paste0("p<0.001 ")


pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = Tissue_ucorbio_beta)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


Fig_3D = ggplot(Tissue_ucorbio_beta, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = default_colors[c(1,4,2)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg12633739", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(values = default_colors[c(1,4,2)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  #scale_fill_manual(values = get_palette("npg", 5)[c(1,3)]) +
  guides(fill = "none") +
  annotate("text", x = 2, y = 0.8, label = p_value_label, size = 4.5)
#stat_compare_means(comparisons = my_comparisons, method = "t.test")

ggsave("Final figures/Fig.3/CpG1_dd.pdf", plot = Fig_3D, width = 4.5, height = 4, units = "in", dpi = 300)


Tissue_ucorbio_beta %>%
  dplyr::group_by(Tissue) %>%
  dplyr::summarise(
    Median = median(Methylation, na.rm = TRUE),
    Q1 = quantile(Methylation, 0.25, na.rm = TRUE),
    Q3 = quantile(Methylation, 0.75, na.rm = TRUE),
    IQR = IQR(Methylation, na.rm = TRUE)
  )




# Figure 4F

plaque_label <- "Plaque"
p_value <- t.test(
  Tissue_ucorbio_beta2$Methylation[Tissue_ucorbio_beta2$Tissue == plaque_label],  # Vascular SMCs
  Tissue_ucorbio_beta2$Methylation[Tissue_ucorbio_beta2$Tissue != plaque_label]   # Other cells
)$p.value

p_value_label <- paste0("p=0.0017")


pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = Tissue_ucorbio_beta2)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


Fig_3E = ggplot(Tissue_ucorbio_beta2, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = default_colors[c(1,4,2)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg24060527", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(values = default_colors[c(1,4,2)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  #scale_fill_manual(values = get_palette("npg", 5)[c(1,3)]) +
  guides(fill = "none") +
  annotate("text", x = 2, y = 0.8, label = p_value_label, size = 4.5)


# Figure 4G

plaque_label <- "Plaque"
p_value <- t.test(
  Tissue_ucorbio_beta3$Methylation[Tissue_ucorbio_beta3$Tissue == plaque_label],  # Vascular SMCs
  Tissue_ucorbio_beta3$Methylation[Tissue_ucorbio_beta3$Tissue != plaque_label]   # Other cells
)$p.value


pval <- wilcox.test(Methylation ~ (Tissue == "Plaque"), data = Tissue_ucorbio_beta3)$p.value
p_value_label <- paste0("p=", signif(pval, 2))



Fig_3F = ggplot(Tissue_ucorbio_beta3, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = default_colors[c(1,4,2)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg10604646", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  scale_fill_manual(values = default_colors[c(1,4,2)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  #scale_fill_manual(values = get_palette("npg", 5)[c(1,3)]) +
  guides(fill = "none") +
  annotate("text", x = 2, y = 0.8, label = p_value_label, size = 4.5)

ggsave("Final figures/Fig.3/CpG3_dd.pdf", plot = Fig_3F, width = 4.5, height = 4, units = "in", dpi = 300)



# Figure 4H

pval <- wilcox.test(Methylation ~ Tissue, data = Cell_ucorbio_beta)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


Cell_ucorbio_beta$Tissue = gsub("Plaque myofibroblasts", "Myofibroblasts", Cell_ucorbio_beta$Tissue)
Cell_ucorbio_beta$Tissue = gsub("Plaque ECs", "ECs", Cell_ucorbio_beta$Tissue)
#Cell_ucorbio_beta$Tissue = factor(Cell_ucorbio_beta$Tissue, levels = c("Myofibroblasts", "ECs"))

Fig_3G = ggplot(Cell_ucorbio_beta, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = get_palette("npg", 5)[c(4,3)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg12633739", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  #scale_fill_manual(values = default_colors[c(3,5)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  scale_fill_manual(values = get_palette("npg", 5)[c(4,3)]) +
  guides(fill = "none") 
#annotate("text", x = 1.5, y = 0.8, label = p_value_label_smc, size = 4.5)
#stat_compare_means(comparisons = my_comparisons, method = "t.test") 


# Figure 4I



pval <- wilcox.test(Methylation ~ Tissue, data = Cell_ucorbio_beta2)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


Cell_ucorbio_beta2$Tissue = gsub("Plaque myofibroblasts", "Myofibroblasts", Cell_ucorbio_beta2$Tissue)
Cell_ucorbio_beta2$Tissue = gsub("Plaque ECs", "ECs", Cell_ucorbio_beta2$Tissue)
#Cell_ucorbio_beta2$Tissue = factor(Cell_ucorbio_beta2$Tissue, levels = c("Myofibroblasts", "ECs"))

Fig_3H = ggplot(Cell_ucorbio_beta2, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = get_palette("npg", 5)[c(4,3)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg24060527", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  #scale_fill_manual(values = default_colors[c(3,5)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  scale_fill_manual(values = get_palette("npg", 5)[c(4,3)]) +
  guides(fill = "none") 
#annotate("text", x = 1.5, y = 0.8, label = p_value_label_smc, size = 4.5)
#stat_compare_means(comparisons = my_comparisons, method = "t.test") 

ggsave("Final figures/Fig.3/CpG2_dd_cell.pdf", plot = Fig_3H, width = 3.8, height = 3.8, units = "in", dpi = 300)



# Figure 4J


pval <- wilcox.test(Methylation ~ Tissue, data = Cell_ucorbio_beta3)$p.value
p_value_label <- paste0("p=", signif(pval, 2))


Cell_ucorbio_beta3$Tissue = factor(Cell_ucorbio_beta3$Tissue, levels = c("ECs", "Myofibroblasts"))

Fig_3I = ggplot(Cell_ucorbio_beta3, aes(x = Tissue, y = Methylation, fill = Tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, color = get_palette("npg", 5)[c(4,3)]) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Proportion of unmethylated cg10604646", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, by = 0.2)) +
  #scale_fill_manual(values = default_colors[c(3,5)]) +
  coord_cartesian(ylim = c(0, 0.85)) +
  scale_fill_manual(values = get_palette("npg", 5)[c(4,3)]) +
  guides(fill = "none") 
#annotate("text", x = 1.5, y = 0.8, label = p_value_label_smc, size = 4.5)
#stat_compare_means(comparisons = my_comparisons, method = "t.test") 



############################# Figure 5 ############################

# Figure 5B

test_cpg3_cfdna = t.test(Unmethylation_CpG3_cfdna ~ Combined_Group, data = clin_uco_flt_lab_284_dd)
p_cpg3_cfdna <- test_cpg3_cfdna$p.value

CpG3_cfdna = ggplot(clin_uco_flt_lab_284_dd, aes(x = Combined_Group, y = log10(Unmethylation_CpG3_cfdna + 1), fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Unmethylated cg10604646 log10(ng/ml plasma)", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  #scale_y_continuous(labels = percent_format(scale = 100), limits = c(0, 0.35), breaks = seq(0, 0.35, by = 0.1)) +
  #coord_cartesian(ylim = c(0, 0.8)) +
  scale_fill_manual(values = get_palette("npg",7)[c(6,3)]) +
  guides(fill = "none") +
  scale_y_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, by = 0.3)) +
  geom_text(data = clin_uco_flt_lab_284_dd, 
            aes(x = 1.5, y = 1, label = paste("p =", signif(p_cpg3_cfdna, 2))),
            size = 4, hjust = 0.5)


# Figure 5C

my_comparisons <- list(c("1-vessel CAD", "No CAD"), c("3-vessel CAD", "1-vessel CAD"),
                       c("3-vessel CAD", "No CAD"))

CpG3_cfdna_3 = ggplot(clin_uco_flt_lab_284_dd, aes(x = Conclusion, y = log10(Unmethylation_CpG3_cfdna + 1), fill = Conclusion)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Unmethylated cg10604646 log10(ng/ml plasma)", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  #scale_y_continuous(labels = percent_format(scale = 100), limits = c(0, 0.35), breaks = seq(0, 0.35, by = 0.1)) +
  #coord_cartesian(ylim = c(0, 0.8)) +
  scale_fill_manual(values = get_palette("npg",5)[c(1,4,3)]) +
  guides(fill = "none") +
  stat_compare_means(comparisons = my_comparisons, method = "t.test")


# Figure 5D

clin_uco_flt_lab_322_dd_mixed$Mean_3CpGs <- rowMeans(
  clin_uco_flt_lab_322_dd_mixed[, c(
    "Unmethylation_CpG1",
    "Unmethylation_CpG2",
    "Unmethylation_CpG3")], na.rm = TRUE)


test_cpg_cfdna_mix = t.test(Mean_3CpGs_cfdna ~ Combined_Group, data = clin_uco_flt_lab_322_dd_mixed)
p_cpg_cfdna_mix <- test_cpg_cfdna_mix$p.value

CpG_cfdna_mix = ggplot(clin_uco_flt_lab_322_dd_mixed, aes(x = Combined_Group, y = log10(Mean_3CpGs_cfdna + 1), fill = Combined_Group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.7) + 
  theme_classic() +
  labs(title = NULL, y = "Unmethylated combined signal log10(ng/ml plasma)", x = NULL, fill = NULL) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        plot.title = element_text(size = 14, hjust = 0.5)) +
  #scale_y_continuous(labels = percent_format(scale = 100), limits = c(0, 0.35), breaks = seq(0, 0.35, by = 0.1)) +
  #coord_cartesian(ylim = c(0, 0.8)) +
  scale_fill_manual(values = get_palette("npg",7)[c(6,3)]) +
  guides(fill = "none") +
  scale_y_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, by = 0.3)) +
  geom_text(data = clin_uco_flt_lab_322_dd_mixed, 
            aes(x = 1.5, y = 1, label = paste("p =", signif(p_cpg_cfdna_mix, 2))),
            size = 4, hjust = 0.5)




