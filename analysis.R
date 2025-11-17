library(tidyverse)
library(pROC)
library(performanceEstimation)
library(caret)
library(effsize)

###### data loading
load("train.Rdata")
df_data = read.csv("results_df_all_samples.csv",header = T)
feature_importances = read.csv("variable_importance.csv", row.names=1,header = T)



###### index boxplots 

# Initialize base dataframe with guaranteed columns
df <- data.frame(
  our_index = df_data$Ensemble_prob_healthy,
  GMHI = scales::rescale(full$GMHI, to = c(0, 1)),
  hiPCA = scales::rescale(full$hiPCA, to = c(0, 1)),
  Shannon.Entropy = scales::rescale(full$Shannon.Entropy, to = c(0, 1)),
  Shannon.Entropy.on.Functions = scales::rescale(full$Shannon.Entropy.on.Functions, to = c(0, 1))
)

label_matrix <- full[, 7:33]  # columns 7:33 are the binary labels
label_matrix$sample_id <- seq_len(nrow(label_matrix))  # add sample ID

# Expand labels to long format
labels_long <- label_matrix %>%
  pivot_longer(-sample_id, names_to = "group", values_to = "value") %>%
  filter(value == 1) %>%
  select(-value)

# Append successful models to df
if (isTRUE(model_status$knn)) df$KNN <- df_data$KNN_prob_healthy
if (isTRUE(model_status$svm)) df$SVM <- df_data$SVM_prob_healthy
if (isTRUE(model_status$lasso)) df$Lasso <- df_data$Lasso_prob_healthy
if (isTRUE(model_status$rf)) df$RF <- df_data$RF_prob_healthy
if (isTRUE(model_status$xgb)) df$XGB <- df_data$XGB_prob_healthy

# Merge the label info into your prediction dataframe
df$sample_id <- seq_len(nrow(df))  # ensure sample ID exists in df
df_expanded <- left_join(labels_long, df, by = "sample_id")

# Dynamically reorder group factor levels so "healthy" is always first
all_levels <- unique(df_expanded$group)
reordered_levels <- c("healthy", setdiff(all_levels, "healthy"))
df_expanded$group <- factor(df_expanded$group, levels = reordered_levels)

# Add 'disease' category: exactly one row per sample
disease_rows <- df_expanded %>%
  filter(group != "healthy") %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  mutate(group = "non-healthy")

# Combine with original df
df_expanded <- rbind(df_expanded, disease_rows)

df_expanded$group <- factor(df_expanded$group, 
                            levels = c("healthy", "non-healthy", setdiff(levels(df_expanded$group), c("healthy", "non-healthy"))))


# ensemble vs other indices, healthy vs diseased only
index_labels <- c(
  our_index = "Ensemble",
  GMHI = "GMHI",
  hiPCA = "hiPCA",
  Shannon.Entropy = "Shannon.Entropy",
  Shannon.Entropy.on.Functions = "Shannon.Entropy.on.Functions"
)

# Only keep labels for columns that exist in df
plot_levels <- intersect(names(index_labels), colnames(df))
plot_labels <- index_labels[plot_levels]
letter_tags = paste0(letters[1:length(plot_labels)], ")")
appended_labels = paste(letter_tags, plot_labels )

# Convert wide to long format
df_long_expanded <- df_expanded %>%
  filter(group %in% c("healthy", "non-healthy", "T2D", "acute_diarrhoea", "CD", "metabolic_syndrome", "hypercholestmia", "hypertension", "metastases", "HF", "cirrhosis", "ACVD")) %>% 
  pivot_longer(
    cols = all_of(plot_levels),
    names_to = "Index_Type",
    values_to = "Index_Value"
  )


# Plot faceted boxplots
p <- ggplot(df_long_expanded, aes(x = group, y = Index_Value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  facet_wrap(~ factor(Index_Type, levels = names(plot_labels), labels = appended_labels), scales = "free_y") +
  theme_minimal() +
  labs(
    x = "Health Status",
    y = "Index Value"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size=10)
  ) +
  scale_fill_brewer(palette = "Set3")
print(p)

ggsave(filename = paste0("results_by_cohort/good_results/index_comparison.png"), plot = p, width = 10, height = 6, dpi = 300)




###### index classification performance comparison

true_labs = factor(df_data$true_label)
levels(true_labs)[levels(true_labs)=="disease"] = "non-healthy"

# ensemble confusion
roc_ensemble = roc(true_labs,df_data$Ensemble_prob_healthy)

ensemble_roc_df <- data.frame(
  sensitivity = roc_ensemble$sensitivities,
  specificity = roc_ensemble$specificities,
  thresholds = roc_ensemble$thresholds
)
ensemble_roc_df$youden_index <- ensemble_roc_df$sensitivity + ensemble_roc_df$specificity - 1
ens_best_index <- which.max(ensemble_roc_df$youden_index)
ens_best_threshold <- ensemble_roc_df$thresholds[ens_best_index]
cat("Best threshold (Youden Index):", ens_best_threshold, "\n")

ens_preds_best <- ifelse(df_data$Ensemble_prob_healthy >= ens_best_threshold, "healthy", "non-healthy")
ens_preds_best = as.factor(ens_preds_best)

confusionMatrix(ens_preds_best, true_labs)

# GMHI confusion
roc_gmhi = roc(true_labs, full$GMHI)
gmhi_roc_df <- data.frame(
  sensitivity = roc_gmhi$sensitivities,
  specificity = roc_gmhi$specificities,
  thresholds = roc_gmhi$thresholds
)

gmhi_predict = ifelse(full$GMHI > 0, "healthy", "non-healthy") %>% as.factor()
confusionMatrix(gmhi_predict, true_labs)

# hiPCA confusion

roc_hipca = roc(true_labs, full$hiPCA, direction="<")
hipca_roc_df <- data.frame(
  sensitivity = roc_hipca$sensitivities,
  specificity = roc_hipca$specificities,
  thresholds = roc_hipca$thresholds
)
hipca_roc_df$youden_index <- hipca_roc_df$sensitivity + hipca_roc_df$specificity - 1
hipca_best_index <- which.max(hipca_roc_df$youden_index)
hipca_best_threshold <- hipca_roc_df$thresholds[hipca_best_index]
cat("Best threshold (Youden Index):", hipca_best_threshold, "\n")

hipca_preds_best <- ifelse(full$hiPCA <= hipca_best_threshold, "healthy", "non-healthy")
hipca_preds_best = as.factor(hipca_preds_best)

confusionMatrix(hipca_preds_best, true_labs)

# shannon entropy confusion

roc_shent = roc(true_labs, full$Shannon.Entropy)
shent_roc_df <- data.frame(
  sensitivity = roc_shent$sensitivities,
  specificity = roc_shent$specificities,
  thresholds = roc_shent$thresholds
)
shent_roc_df$youden_index <- shent_roc_df$sensitivity + shent_roc_df$specificity - 1
shent_best_index <- which.max(shent_roc_df$youden_index)
shent_best_threshold <- shent_roc_df$thresholds[shent_best_index]
cat("Best threshold (Youden Index):", shent_best_threshold, "\n")

shent_preds_best <- ifelse(full$Shannon.Entropy >= shent_best_threshold, "healthy", "non-healthy")
shent_preds_best = as.factor(shent_preds_best)

confusionMatrix(shent_preds_best, true_labs)

# shannon entropy on functions confusion

roc_shentf = roc(true_labs, full$Shannon.Entropy.on.Functions)
shentf_roc_df <- data.frame(
  sensitivity = roc_shentf$sensitivities,
  specificity = roc_shentf$specificities,
  thresholds = roc_shentf$thresholds
)
shentf_roc_df$youden_index <- shentf_roc_df$sensitivity + shentf_roc_df$specificity - 1
shentf_best_index <- which.max(shentf_roc_df$youden_index)
shentf_best_threshold <- shentf_roc_df$thresholds[shentf_best_index]
cat("Best threshold (Youden Index):", shentf_best_threshold, "\n")

shentf_preds_best <- ifelse(full$Shannon.Entropy.on.Functions >= shentf_best_threshold, "healthy", "non-healthy")
shentf_preds_best = as.factor(shentf_preds_best)

confusionMatrix(shentf_preds_best, true_labs)

###### ROC plot

plot(roc_ensemble, col="black", lwd=2, lty=1,main="ROC Curves for Multiple Indexes")
plot(roc_gmhi, col="blue", lwd=2, lty=2,add=T) 
plot(roc_hipca, col="red", lwd=2, lty=3,add=T) 
plot(roc_shent, col="darkgreen", lwd=2, lty=4,add=T) 
plot(roc_shentf, col="purple", lwd=2, lty=5,add=T) 

legend("bottomright",
       legend=c(paste0("Ensemble (AUC = ", round(auc(roc_ensemble),4),")"),
                paste0("GMHI (AUC = ", round(auc(roc_gmhi),4),")"),
                paste0("hiPCA (AUC = ", round(auc(roc_hipca),4),")"),
                paste0("Shannon Entropy (AUC = ", round(auc(roc_shent),4),")"),
                paste0("Shannon Entropy on Functions (AUC = ", round(auc(roc_shentf),4),")")),
       col=c("black","blue","red","darkgreen","purple"),
       lwd=2,
       lty=c(1,2,3,4,5))



###### index distribution comparison

ens_wil <- wilcox.test(Ensemble_prob_healthy ~ true_labs, data=df_data, exact = FALSE)
ens_wil
healthy_vals = df_data$Ensemble_prob_healthy[true_labs == "healthy"]
disease_vals = df_data$Ensemble_prob_healthy[true_labs == "non-healthy"]
ens_delta = cliff.delta(healthy_vals, disease_vals)
ens_delta

gmhi_wil <- wilcox.test(GMHI ~ true_labs, data=full, exact = FALSE)
gmhi_wil
healthy_vals = full$GMHI[true_labs == "healthy"]
disease_vals = full$GMHI[true_labs == "non-healthy"]
gmhi_delta = cliff.delta(healthy_vals, disease_vals)
gmhi_delta

hipca_wil <- wilcox.test(hiPCA ~ true_labs, data=full, exact = FALSE)
hipca_wil
healthy_vals = full$hiPCA[true_labs == "healthy"]
disease_vals = full$hiPCA[true_labs == "non-healthy"]
hipca_delta = cliff.delta(healthy_vals, disease_vals)
hipca_delta


shent_wil <- wilcox.test(Shannon.Entropy ~ true_labs, data=full, exact = FALSE)
shent_wil
healthy_vals = full$Shannon.Entropy[true_labs == "healthy"]
disease_vals = full$Shannon.Entropy[true_labs == "non-healthy"]
shent_delta = cliff.delta(healthy_vals, disease_vals)
shent_delta


shentf_wil <- wilcox.test(Shannon.Entropy.on.Functions ~ true_labs, data=full, exact = FALSE)
shentf_wil
healthy_vals = full$Shannon.Entropy.on.Functions[true_labs == "healthy"]
disease_vals = full$Shannon.Entropy.on.Functions[true_labs == "non-healthy"]
shentf_delta = cliff.delta(healthy_vals, disease_vals)
shentf_delta


###### variable importance plot


feat_df = data.frame(feat_names=rownames(feature_importances),
                     imp=feature_importances[,1])

feat_df = feat_df[order(feat_df$imp, decreasing = T), ]
feat_df = head(feat_df, 20)
feat_df = feat_df[nrow(feat_df):1,]
feat_df$feat_names = factor(feat_df$feat_names, levels=feat_df$feat_names)

ggplot(head(feat_df, 20) |> 
         dplyr::mutate(feat_names = forcats::fct_reorder(feat_names, imp)),
       aes(x = imp, y = feat_names)) +
  geom_col(width = 0.3, fill = "darkgray") +
  #theme_minimal() +
  labs(x = "Importance",
       y = "Feature",
       title = "Top 20 Important Features in Ensemble Model")

