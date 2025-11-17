# Load required libraries
library(caret)
library(pROC)
library(glmnet)
library(ranger)
library(xgboost)
library(RankAggreg)
library(tidyverse)
library(performanceEstimation)

# Load data and selected features
load("train.RData")
load("selected_features_KS_Cliff.RData")


# Combine selected pathway and taxonomy features
data <- cbind(
  paths[, pathway_results$selected_features, drop = FALSE],
  taxa[, taxonomy_results$selected_features, drop = FALSE]
)

labels <- full$healthy
labels_factor <- factor(labels, levels = c(0, 1), labels = c("disease", "healthy"))


# Define 5-fold CV with saved predictions
ctrl_cv_pred <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  verboseIter = TRUE
)

# Initialize results dataframe
results_df <- data.frame(true_label = labels_factor)

model_status <- list(knn = TRUE, svm = TRUE, lasso = TRUE, rf = TRUE, xgb = TRUE)

# ----- KNN -----
knn_grid <- expand.grid(k = c(3, 5, 7, 9, 11))
knn_fit <- tryCatch({
  train(data, labels_factor, method = "knn", tuneGrid = knn_grid, metric = "ROC", trControl = ctrl_cv_pred)
}, error = function(e) {
  cat("KNN model failed:", conditionMessage(e), "\n")
  model_status$knn <- FALSE
  NULL
})
if (!is.null(knn_fit)) {
  best_k <- knn_fit$bestTune$k
  results_df$KNN_prob_healthy <- knn_fit$pred[order(knn_fit$pred$rowIndex), "healthy"]
}


# ----- SVM -----
svm_grid <- expand.grid(C = c(0.01, 0.05, 0.1, 0.5), sigma = c(0.01, 0.05, 0.1, 0.5))
svm_fit <- tryCatch({
  train(data, labels_factor, method = "svmRadial", tuneGrid = svm_grid, metric = "ROC", trControl = ctrl_cv_pred)
}, error = function(e) {
  cat("SVM model failed:", conditionMessage(e), "\n")
  model_status$svm <- FALSE
  NULL
})
if (!is.null(svm_fit)) {
  best_C <- svm_fit$bestTune$C
  best_sigma <- svm_fit$bestTune$sigma
  results_df$SVM_prob_healthy <- svm_fit$pred[order(svm_fit$pred$rowIndex), "healthy"]
}


# ----- Lasso Logistic Regression -----
lasso_grid <- expand.grid(alpha = 1, lambda = 10^seq(-4, 1, length = 100))
lasso_fit <- tryCatch({
  train(data, labels_factor, method = "glmnet", tuneGrid = lasso_grid, metric = "ROC", trControl = ctrl_cv_pred)
}, error = function(e) {
  cat("Lasso model failed:", conditionMessage(e), "\n")
  model_status$lasso <- FALSE
  NULL
})
if (!is.null(lasso_fit)) {
  best_lambda <- lasso_fit$bestTune$lambda
  results_df$Lasso_prob_healthy <- lasso_fit$pred[order(lasso_fit$pred$rowIndex), "healthy"]
}

# ----- Random Forest -----
mtry_range <- floor(sqrt(ncol(data)))
rf_grid <- expand.grid(
  mtry = seq(5, mtry_range + 10, by = 3),
  splitrule = c("gini","extratrees"),
  min.node.size = c(1, 3, 5, 10)
)
rf_fit <- tryCatch({
  train(data, labels_factor, method = "ranger", tuneGrid = rf_grid, trControl = ctrl_cv_pred, num.trees = 500, importance = 'impurity', metric = "ROC")
}, error = function(e) {
  cat("Random Forest model failed:", conditionMessage(e), "\n")
  model_status$rf <- FALSE
  NULL
})
if (!is.null(rf_fit)) {
  best_rf <- rf_fit$bestTune
  results_df$RF_prob_healthy <- rf_fit$pred[order(rf_fit$pred$rowIndex), "healthy"]
}

# ----- XGBoost -----
xgb_grid <- expand.grid(
  nrounds = c(100, 200),
  eta = c(0.05, 0.3),
  max_depth = seq(3,12,by=3),
  gamma = c(0, 1, 2),
  colsample_bytree = c(0.8),
  min_child_weight = c(1, 5),
  subsample = c(0.8)
)
xgb_fit <- tryCatch({
  train(data, labels_factor, method = "xgbTree", tuneGrid = xgb_grid, trControl = ctrl_cv_pred, metric = "ROC")
}, error = function(e) {
  cat("XGBoost model failed:", conditionMessage(e), "\n")
  model_status$xgb <- FALSE
  NULL
})
if (!is.null(xgb_fit)) {
  best_xgb <- xgb_fit$bestTune
  results_df$XGB_prob_healthy <- xgb_fit$pred[order(xgb_fit$pred$rowIndex), "healthy"]
}

#------------------------------
# Helper Function: Train Classifier (with best hyperparameters)
#------------------------------
train_classifier <- function(clf_name, X, y) {
  if (!model_status[[clf_name]]) {
    cat("  Skipping", clf_name, "because it previously failed in model tuning.\n")
    return(NULL)
  }
  
  y_factor <- factor(y, levels = c(0, 1), labels = c("disease", "healthy"))
  
  if (clf_name == "lasso") {
    model <- glmnet(as.matrix(X), y, alpha = 1, lambda = best_lambda, family = "binomial")
    
  } else if (clf_name == "knn") {
    model <- train(x = X, y = y_factor,
                   method = "knn",
                   tuneGrid = expand.grid(k = best_k),
                   trControl = trainControl(method = "none"))
    
  } else if (clf_name == "svm") {
    model <- train(x = X, y = y_factor,
                   method = "svmRadial",
                   tuneGrid = expand.grid(C = best_C, sigma = best_sigma),
                   trControl = trainControl(method = "none", classProbs = TRUE),
                   metric = "ROC")
    
  } else if (clf_name == "rf") {
    model <- train(x = X, y = y_factor,
                   method = "ranger",
                   tuneGrid = best_rf,
                   num.trees = 500,
                   importance = 'impurity',
                   trControl = trainControl(method = "none"))
    
  } else if (clf_name == "xgb") {
    model <- train(x = X, y = y_factor,
                   method = "xgbTree",
                   tuneGrid = best_xgb,
                   trControl = trainControl(method = "none"),
                   verbose = FALSE)
    
  } else {
    stop("Classifier not implemented!")
  }
  
  return(model)
}

#------------------------------
# Function: Adaptive Ensemble (OOB version)
#------------------------------
adaptive_ensemble_oob <- function(data, labels,
                                  classifiers = c("lasso", "knn", "svm", "rf", "xgb"),
                                  N_bootstrap = 10,
                                  metrics = c("Accuracy", "Sensitivity", "Specificity", "AUC"),
                                  weights = NULL,
                                  aggregation_method = "CE") {
  
  M <- length(classifiers)
  n <- nrow(data)
  K <- length(metrics)
  p <- ncol(data)
  
  selected_models <- list()
  selected_names <- character(N_bootstrap)
  oob_indices <- list()  # store OOB indices per bootstrap
  vote_matrix <- matrix(NA, nrow = n, ncol = N_bootstrap)
  prob_matrix <- matrix(NA, nrow = n, ncol = N_bootstrap)
  importance_matrix <- matrix(0, nrow = N_bootstrap, ncol = p)
  colnames(importance_matrix) <- colnames(data)
  
  for (j in 1:N_bootstrap) {
    cat("Bootstrap", j, "of", N_bootstrap, "\n")
    
    set.seed(j)
    idx_boot <- sample(1:n, floor(0.632 * n), replace = TRUE)
    y_boot <- labels[idx_boot]
    
    # Skip bootstrap if only one class present
    if (length(unique(y_boot)) < 2) {
      cat("  Skipped (only one class in bootstrap)
")
      next
    }
    
    idx_oob <- setdiff(1:n, idx_boot)
    
    if (length(idx_oob) == 0) next
    
    X_boot <- data[idx_boot, ]
    X_oob <- data[idx_oob, ]
    y_oob <- labels[idx_oob]
    
    # Dynamically apply SMOTE if needed
    tab <- table(y_boot)
    minority_ratio <- min(tab) / sum(tab)
    if (minority_ratio < 0.3) {
      cat("  Applying SMOTE on bootstrap sample due to imbalance\n")
      n_min <- min(tab)
      if(n_min >= 5){
        n_maj <- max(tab)
        target_min <- n_maj
        perc.over <- round((target_min - n_min) / n_min)
        target_maj <- round(target_min * 1.5)
        perc.under <- round(target_maj / target_min)
        
        boot_df <- data.frame(X_boot, y = as.factor(y_boot))
        
        # Remove NA before SMOTE
        boot_df <- boot_df[complete.cases(boot_df), ]
        
        # Remove near-zero variance features
        nzv <- apply(boot_df[, -ncol(boot_df)], 2, function(col) sd(col, na.rm = TRUE) > 0)
        boot_df <- boot_df[, c(nzv, TRUE)]  # keep all non-constant + target
        
        # Run SMOTE
        boot_df <- smote(y ~ ., data = boot_df, perc.over = perc.over, perc.under = perc.under)
        
        # Remove any resulting NA again
        boot_df <- boot_df[complete.cases(boot_df), ]
        
        y_boot <- as.numeric(as.character(boot_df$y))
        X_boot <- boot_df[, !(names(boot_df) == "y")]
      }
      else{
        cat("  SMOTE skipped due to too few minority samples (n =", n_min, ")\n")
      }
    }
    
    performance_matrix <- matrix(NA, nrow = M, ncol = K)
    rownames(performance_matrix) <- classifiers
    colnames(performance_matrix) <- metrics
    
    for (m in 1:M) {
      clf_name <- classifiers[m]
      
      model <- tryCatch(train_classifier(clf_name, X_boot, y_boot),
                        error = function(e) {
                          cat("  Skipping", clf_name, "due to training error:
", conditionMessage(e), "
")
                          return(NULL)
                        })
      
      if (is.null(model)) {
        performance_matrix[m, ] <- 0  # Set row to zero if model is NULL
        next
      }
      
      if (clf_name == "lasso") {
        prob <- predict(model, newx = as.matrix(X_oob), type = "response")
        pred <- ifelse(prob >= 0.5, 1, 0)
      } else {
        prob <- NULL
        pred <- predict(model, X_oob)
        pred <- as.character(pred)
        pred[pred == "healthy"] <- 1
        pred[pred == "disease"] <- 0
        pred <- as.numeric(pred)
      }
      
      cm <- confusionMatrix(factor(pred, levels = c(0, 1)), factor(y_oob, levels = c(0, 1)))
      performance_matrix[m, "Accuracy"] <- cm$byClass["Balanced Accuracy"]
      performance_matrix[m, "Sensitivity"] <- cm$byClass["Sensitivity"]
      performance_matrix[m, "Specificity"] <- cm$byClass["Specificity"]
      
      if (clf_name == "lasso") {
        prob_numeric <- as.numeric(prob)
      } else {
        prob_numeric <- as.numeric(pred)
      }
      if (!is.null(prob_numeric) && length(unique(y_oob)) == 2) {
        roc_obj <- tryCatch(roc(y_oob, prob_numeric, quiet = TRUE), error = function(e) NULL)
        if (!is.null(roc_obj)) {
          performance_matrix[m, "AUC"] <- auc(roc_obj)
        }
      }
    }
    
    ranked_lists <- apply(performance_matrix, 2, function(x) {
      rank(-x, ties.method = "min")
    })
    ranked_lists <- as.list(as.data.frame(ranked_lists))
    ranked_lists <- lapply(ranked_lists, function(r) order(r))
    
    if (is.null(weights)) weights <- rep(1, K)
    
    agg <- suppressMessages(RankAggreg(t(as.data.frame(ranked_lists)), k = M, weights = NULL, method = aggregation_method, verbose = FALSE))
    best_clf_idx <- agg$top.list[1]
    best_clf <- classifiers[best_clf_idx]
    selected_names[j] <- best_clf
    
    best_model <- train_classifier(best_clf, X_boot, y_boot)
    selected_models[[j]] <- list(model = best_model, classifier = best_clf)
    oob_indices[[j]] <- idx_oob
    
    #--------------------------
    # OOB-based per-sample prediction
    #--------------------------
    
    idx_oob <- oob_indices[[j]]
    model_info <- selected_models[[j]]
    
    if (is.null(idx_oob)) next
    
    if (model_info$classifier == "lasso") {
      prob <- predict(model_info$model, newx = as.matrix(data[idx_oob, ]), type = "response")
      pred <- ifelse(prob >= 0.5, 1, 0)
    } else {
      pred <- predict(model_info$model, data[idx_oob, ])
      pred <- as.character(pred)
      pred[pred == "healthy"] <- 1
      pred[pred == "disease"] <- 0
      pred <- as.numeric(pred)
      prob <- as.numeric(pred)
    }
    
    vote_matrix[idx_oob, j] <- pred
    prob_matrix[idx_oob, j] <- prob
    
    #----------------------------
    # Feature importance
    #----------------------------
    
    perm_importance <- numeric(p)
    for (k in 1:p) {
      X_perm <- X_oob
      X_perm[, k] <- sample(X_perm[, k])
      
      if (model_info$classifier == "lasso") {
        prob_perm <- predict(model_info$model, newx = as.matrix(X_perm), type = "response")
        pred_perm <- ifelse(prob_perm >= 0.5, 1, 0)
      } else {
        pred_perm <- predict(model_info$model, X_perm)
        pred_perm <- as.character(pred_perm)
        pred_perm[pred_perm == "healthy"] <- 1
        pred_perm[pred_perm == "disease"] <- 0
        pred_perm <- as.numeric(pred_perm)
        prob_perm <- as.numeric(pred_perm)
      }
      
      error_orig <- mean(pred != y_oob)
      error_perm <- mean(pred_perm != y_oob)
      perm_importance[k] <- error_perm - error_orig
    }
    importance_matrix[j, ] <- perm_importance
    
  }
  
  final_prob <- rowMeans(prob_matrix, na.rm = TRUE)
  final_pred <- ifelse(final_prob >= 0.5, 1, 0)
  var_importance <- colMeans(importance_matrix, na.rm = TRUE)
  
  # Handle samples never selected as OOB
  missing_idx <- which(is.na(final_prob))
  if (length(missing_idx) > 0) {
    cat("Filling", length(missing_idx), "samples not included in any OOB set...
")
    for (i in missing_idx) {
      all_probs <- c()
      all_preds <- c()
      for (mod in selected_models) {
        if (mod$classifier == "lasso") {
          prob <- predict(mod$model, newx = as.matrix(data[i, , drop = FALSE]), type = "response")
          pred <- ifelse(prob >= 0.5, 1, 0)
        } else {
          pred <- predict(mod$model, data[i, , drop = FALSE])
          pred <- as.character(pred)
          pred[pred == "healthy"] <- 1
          pred[pred == "disease"] <- 0
          pred <- as.numeric(pred)
          prob <- as.numeric(pred)
        }
        all_probs <- c(all_probs, prob)
        all_preds <- c(all_preds, pred)
      }
      final_prob[i] <- mean(all_probs)
      final_pred[i] <- ifelse(final_prob[i] >= 0.5, 1, 0)
    }
  }
  
  return(list(probability = final_prob,
              prediction = final_pred,
              models = selected_models,
              variable_importance = var_importance,
              selection_freq = table(selected_names)))
}

# Filter classifiers based on model_status
available_classifiers <- names(model_status)[unlist(model_status) == TRUE]

results <- adaptive_ensemble_oob(
  data = data,
  labels = labels,
  N_bootstrap = 2000,
  classifiers = available_classifiers
)

print(results$selection_freq)
results_df$Ensemble_prob_healthy <- results$probability

# Save result
save(results, test_data, test_labels_factor, model_status, file="ensemble.RData")
write.csv(results_df, file = "results_df_all_samples.csv", row.names = FALSE)
write.csv(results$variable_importance, file = "variable_importance.csv")
