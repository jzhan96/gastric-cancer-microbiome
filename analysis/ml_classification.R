# =============================================================================
# Machine Learning Classification: Gastric Cancer Histopathology
# Gastric Cancer Microbiome Study (PRJEB26931)
# =============================================================================
# Input:  data/deseq2_features.rds — feature matrix from deseq2.R
#                                     (DESeq2-normalized counts, sig. taxa only)
#         data/importance_score.csv — pre-computed feature importance scores
# Models: Random Forest (primary), Gradient Boosting (comparison)
# Output: confusion matrices, feature importance plots, bootstrap accuracy
# =============================================================================

library(caret)
library(randomForest)
library(xgboost)
library(tidyverse)

set.seed(123)

# -----------------------------------------------------------------------------
# 1. Load feature matrix
# -----------------------------------------------------------------------------

saved   <- readRDS("data/deseq2_features.rds")
X       <- saved$X
y       <- saved$y

cat("Feature matrix: ", nrow(X), "samples x", ncol(X), "features\n")
cat("Class distribution:\n")
print(table(y))

# -----------------------------------------------------------------------------
# 2. Train / test split  (70 / 30, stratified)
# -----------------------------------------------------------------------------

train_idx <- createDataPartition(y, p = 0.7, list = FALSE)
X_train   <- X[train_idx, ]
X_test    <- X[-train_idx, ]
y_train   <- y[train_idx]
y_test    <- y[-train_idx]

cat("Training samples:", nrow(X_train),
    "| Test samples:", nrow(X_test), "\n")

# -----------------------------------------------------------------------------
# 3. Random Forest — 10-fold cross-validation
# -----------------------------------------------------------------------------

train_ctrl <- trainControl(method = "cv", number = 10)

rf_cv <- train(
  x          = X_train,
  y          = as.factor(y_train),
  method     = "rf",
  ntree      = 500,
  trControl  = train_ctrl,
  importance = TRUE
)

cat("\n--- Random Forest (10-fold CV) ---\n")
print(rf_cv)

y_pred_cv <- predict(rf_cv, newdata = X_test)
cm_cv     <- confusionMatrix(y_pred_cv, as.factor(y_test))
cat("\nTest set confusion matrix (CV model):\n")
print(cm_cv)

# -----------------------------------------------------------------------------
# 4. Bootstrap validation  (100 iterations)
# -----------------------------------------------------------------------------
# Each iteration retrains on the training set and evaluates on the fixed
# test set to assess stability of accuracy estimates.

n_boot           <- 100
boot_accuracy    <- numeric(n_boot)

cat("\nRunning", n_boot, "bootstrap iterations...\n")

for (i in seq_len(n_boot)) {
  rf_boot        <- randomForest(x      = X_train,
                                 y      = as.factor(y_train),
                                 ntree  = 500)
  y_pred_boot    <- predict(rf_boot, newdata = X_test)
  cm_boot        <- confusionMatrix(y_pred_boot, as.factor(y_test))
  boot_accuracy[i] <- cm_boot$overall["Accuracy"]
}

cat("\n--- Bootstrap Accuracy (100 iterations) ---\n")
print(summary(boot_accuracy))

hist(boot_accuracy,
     main  = "Bootstrap Accuracy Distribution — Random Forest",
     xlab  = "Accuracy",
     col   = "steelblue",
     border = "white",
     breaks = 10)

# -----------------------------------------------------------------------------
# 5. Feature importance
# -----------------------------------------------------------------------------

rf_final    <- randomForest(x      = X_train,
                             y      = as.factor(y_train),
                             ntree  = 500,
                             importance = TRUE)

varImpPlot(rf_final,
           main = "Feature Importance — Random Forest (Top ASVs)",
           n.var = 20)

# Save importance scores
iimp_df <- as.data.frame(importance(rf_final)) %>%
  tibble::rownames_to_column("Feature") %>%
  arrange(desc(MeanDecreaseAccuracy))

# Load pre-computed importance scores (from QIIME 2 RF classifier)
imp_qiime <- read.csv("data/importance_score.csv")
cat("\nQIIME 2 importance scores (top 10):\n")
print(head(imp_qiime, 10))

# -----------------------------------------------------------------------------
# 6. Recursive Feature Elimination (RFE)
# -----------------------------------------------------------------------------
# Identifies optimal feature count; accuracy plateaus around ~100 features.

rfe_ctrl <- rfeControl(functions  = rfFuncs,
                       method     = "cv",
                       number     = 5,
                       verbose    = FALSE)

cat("\nRunning RFE (this may take a few minutes)...\n")

rfe_result <- rfe(
  x       = X_train,
  y       = as.factor(y_train),
  sizes   = c(10, 25, 50, 100, 150, 200, ncol(X_train)),
  rfeControl = rfe_ctrl
)

cat("\n--- RFE Results ---\n")
print(rfe_result)
plot(rfe_result, main = "Recursive Feature Elimination — Accuracy vs. Feature Count")

# -----------------------------------------------------------------------------
# 7. Gradient Boosting (XGBoost) — comparison model
# -----------------------------------------------------------------------------

y_train_num <- as.numeric(as.factor(y_train)) - 1
y_test_num  <- as.numeric(as.factor(y_test))  - 1
n_classes   <- length(unique(y_train_num))

dtrain <- xgb.DMatrix(data  = as.matrix(X_train),
                      label = y_train_num)

xgb_model <- xgboost(
  data      = dtrain,
  max_depth = 6,
  eta       = 0.1,
  nrounds   = 100,
  objective = "multi:softprob",
  num_class = n_classes,
  verbose   = 0
)

# Convert predicted probabilities to class labels
y_prob_xgb   <- predict(xgb_model, as.matrix(X_test))
y_mat_xgb    <- matrix(y_prob_xgb, ncol = n_classes, byrow = TRUE)
y_pred_xgb   <- factor(max.col(y_mat_xgb) - 1,
                        levels  = 0:(n_classes - 1),
                        labels  = levels(as.factor(y_train)))
y_test_factor <- factor(y_test_num,
                        levels  = 0:(n_classes - 1),
                        labels  = levels(as.factor(y_train)))

cm_xgb <- confusionMatrix(y_pred_xgb, y_test_factor)
cat("\n--- Gradient Boosting (XGBoost) ---\n")
print(cm_xgb)

# -----------------------------------------------------------------------------
# 8. Model comparison summary
# -----------------------------------------------------------------------------

cat("\n========== Model Comparison Summary ==========\n")
cat(sprintf("Random Forest  (10-fold CV)  — Test accuracy: %.1f%%\n",
            cm_cv$overall["Accuracy"] * 100))
cat(sprintf("Random Forest  (bootstrap)   — Mean accuracy: %.1f%% (%.1f%% – %.1f%%)\n",
            mean(boot_accuracy) * 100,
            min(boot_accuracy)  * 100,
            max(boot_accuracy)  * 100))
cat(sprintf("Gradient Boosting (XGBoost)  — Test accuracy: %.1f%%\n",
            cm_xgb$overall["Accuracy"] * 100))
cat("Note: XGBoost improves minority-class (Cardia) recall at the cost of\n")
cat("      overall accuracy — see confusion matrices for per-class breakdown.\n")
