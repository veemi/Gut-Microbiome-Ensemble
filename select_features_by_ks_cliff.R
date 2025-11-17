library(effsize)    # For Cliff's Delta
library(kSamples)   # For K-S test
library(dplyr)

select_features_by_ks_cliff <- function(data,
                                        ks_thresh = 1e-3,
                                        cliff_thresh = 0.15,
                                        nonzero_prop_thresh = 0.01,
                                        scale_factor = 1e4,
                                        group_var = "group",
                                        verbose = FALSE,
                                        return_scores = FALSE) {
  if (!group_var %in% colnames(data)) {
    stop("The input data must contain a 'group' column with 0 (disease) and 1 (healthy).")
  }
  
  group_vals <- data[[group_var]]
  data_mat <- data %>% select(-all_of(group_var))
  
  # Filter: only keep features with > threshold non-zero and non-zero variance
  nonzero_prop <- colMeans(data_mat != 0)
  data_mat <- data_mat[, nonzero_prop > nonzero_prop_thresh, drop = FALSE]
  data_mat <- data_mat[, apply(data_mat, 2, var) > 0, drop = FALSE]
  data_mat <- data_mat * scale_factor
  
  healthy_ids <- which(group_vals == 1)
  disease_ids <- which(group_vals == 0)
  
  # Run tests
  feature_tests <- function(i) {
    var_name <- colnames(data_mat)[i]
    group1 <- data_mat[healthy_ids, i]
    group2 <- data_mat[disease_ids, i]
    ks_p <- ks.test(group1, group2)$p.value
    cliff_d <- cliff.delta(group1, group2)$estimate
    return(c(var_name, ks_p, cliff_d))
  }
  
  results <- sapply(1:ncol(data_mat), feature_tests)
  results <- as.data.frame(t(results))
  colnames(results) <- c("feature", "KS_pvalue", "Cliff_delta")
  results$KS_pvalue <- as.numeric(results$KS_pvalue)
  results$Cliff_delta <- as.numeric(results$Cliff_delta)
  
  # Apply thresholds
  selected <- results %>%
    filter(KS_pvalue < ks_thresh, abs(Cliff_delta) >= cliff_thresh)
  
  # Fallback: include features that satisfy either criterion
  if (nrow(selected) == 0) {
    if (verbose) message("No features passed both KS and Cliff thresholds. Using union of either criterion.")
    selected <- results %>%
      filter(KS_pvalue < ks_thresh | abs(Cliff_delta) >= cliff_thresh)
  }
  
  selected_names <- selected$feature
  filtered_data <- data_mat[, selected_names, drop = FALSE]
  
  output <- list(
    filtered_data = filtered_data,
    selected_features = selected_names
  )
  if (return_scores) {
    output$full_result_table <- results
  }
  
  return(output)
}

# --- Example Usage and Save ---

# Load dataset
load("train.RData")

# Pathway selection
paths$group <- full$healthy
pathway_results <- select_features_by_ks_cliff(data = paths, verbose = TRUE, return_scores = TRUE)

# Taxonomy selection
taxa$group <- full$healthy
taxonomy_results <- select_features_by_ks_cliff(data = taxa, verbose = TRUE, return_scores = TRUE)

# Save both results to RData file
save(pathway_results, taxonomy_results, file = "selected_features_KS_Cliff.RData")
