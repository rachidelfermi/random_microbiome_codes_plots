library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
library(randomForest)
library(caret)
library(e1071)
library(nnet)       # For multinom (multiclass GLM)
library(pROC)       # For multi-class ROC using multiclass.roc
library(ggpubr)
library(patchwork)
library(ggClusterNet)  # Assuming you have this package installed


path= "/home/bio/Genomics/dada2_github/malika/malika_16s/16s_vaginal_microbiota_malika/results"
setwd(path)

# Load the phyloseq object
ps =  readRDS("phyloseq_object.rds")
#adapt metadata to the script
sample_data(ps)$Group <- sample_data(ps)$Category
ps <- ps %>%
  subset_samples(Group %in% c("CC after treatment", "Control", "Precancer")) %>%
  filter_OTU_ps(300)  # Adjust filtering as needed

group  = "Group"
matpath = paste(otupath,"/Machine_learing/",sep = "")
dir.create(matpath )


MicroRF <- function(otu = NULL, tax = NULL, map = NULL, tree = NULL,
                    ps = NULL, group = "Group",
                    optimal = 20, rfcv = FALSE, nrfcvnum = 5, min = -1, max = 5) {
  
  # 1. Data Input and Scaling using ggClusterNet functions.
  ps <- ggClusterNet::inputMicro(otu, tax, map, tree, ps, group = group) %>%
    ggClusterNet::scale_micro()
  mapping <- as.data.frame(phyloseq::sample_data(ps))
  otutab  <- as.data.frame(ggClusterNet::vegan_otu(ps))
  
  # 2. Rename OTU columns for clarity.
  colnames(otutab) <- paste("wentao", colnames(otutab), sep = "")
  
  # 3. Set the classification group using the provided column name.
  otutab$group <- factor(mapping[[group]])
  
  # 4. Train the random forest classifier.
  model_rf <- randomForest::randomForest(group ~ ., data = otutab, 
                                         importance = TRUE, 
                                         proximity = TRUE)
  print(model_rf)
  
  # 5. Extract the confusion matrix and compute accuracy rates.
  Confusion_matrix <- as.data.frame(model_rf$confusion)
  Confusion_matrix$class.error <- round(Confusion_matrix$class.error, 3)
  Confusion_matrix$Group <- row.names(Confusion_matrix)
  Confusion_matrix <- dplyr::select(Confusion_matrix, Group, dplyr::everything())
  
  model_Accuracy_rates <- paste(
    round(100 - tail(model_rf$err.rate[, 1], 1) * 100, 2), "%"
  )
  model_Accuracy_rates <- data.frame(
    ID = "model Accuracy rates",
    model_Accuracy_rates = model_Accuracy_rates
  )
  colnames(model_Accuracy_rates) <- c("Random foreest", "Fu wilt model")
  
  tab2 <- ggpubr::ggtexttable(Confusion_matrix, rows = NULL)
  tab1 <- ggpubr::ggtexttable(model_Accuracy_rates, rows = NULL)
  pn <- tab1 / tab2  # Combine tables using patchwork
  
  # 6. Optional: Run cross-validation if requested.
  if (rfcv) {
    result <- Micro.rfcv(otu = NULL, tax = NULL, map = NULL, tree = NULL,
                         ps = ps, group = group, optimal = 20, nrfcvnum = 6)
    prfcv <- result[[1]]  # Cross-validation plot.
    rfcvtable <- result[[3]]
  } else {
    prfcv <- NULL
    rfcvtable <- NULL
  }
  
  # 7. Compute feature importance and prepare for plotting.
  a <- as.data.frame(round(randomForest::importance(model_rf), 2))
  a$id <- row.names(a)
  row.names(a) <- gsub("wentao", "", row.names(a))
  a$id <- gsub("wentao", "", a$id)
  
  a2 <- dplyr::arrange(a, desc(MeanDecreaseAccuracy)) %>% as.data.frame()
  row.names(a2) <- a2$id
  a3 <- head(a2, n = optimal)
  
  taxonomy <- as.data.frame(ggClusterNet::vegan_tax(ps))
  tax <- taxonomy[rownames(a3), ]
  a3 <- merge(a3, tax, by = "row.names", all = FALSE)
  row.names(a3) <- a3$Row.names
  a3$Row.names <- NULL
  
  # 8. Calculate mean abundance by group.
  OTU <- ggClusterNet::vegan_otu(ps)
  design <- as.data.frame(phyloseq::sample_data(ps))
  iris.split <- split(as.data.frame(OTU), design[[group]])
  iris.apply <- lapply(iris.split, function(x) colMeans(x, na.rm = TRUE))
  norm2 <- do.call(rbind, iris.apply) %>% t()
  colnames(norm2) <- paste(colnames(norm2), "mean", sep = "")
  
  ind_fal <- merge(a3, norm2, by = "row.names", all = FALSE)
  
  # 9. Create a "fire bar" plot to show feature importance.
  p1 <- ggplot(a3, aes(x = MeanDecreaseAccuracy, 
                       y = reorder(id, MeanDecreaseAccuracy))) +
    geom_point(size = 6, pch = 21, fill = "#9ACD32", color = "#9ACD32") +
    geom_segment(aes(yend = id), xend = 0, size = 3, color = "#9ACD32") +
    geom_label(aes(x = MeanDecreaseAccuracy * 1.1, label = Phylum), size = 3) +
    theme_classic()
  
  # 10. Create a polar bar chart for feature importance.
  a3 <- dplyr::arrange(a3, desc(MeanDecreaseAccuracy))
  a3$iid <- paste(1:length(a3$id))
  angle1 <- 90 - 360 * (as.numeric(a3$iid) - 0.5) / length(a3$id)
  a3$id <- factor(a3$id, levels = a3$id)
  
  p2 <- a3 %>%
    ggplot(aes(x = factor(id), y = MeanDecreaseAccuracy, label = Phylum)) +
    geom_bar(stat = "identity", fill = "blue") +
    geom_text(hjust = 0, angle = angle1, alpha = 1) +
    coord_polar() +
    ylim(c(min, max)) +
    theme_void()
  
  # Return a list of outputs: two plots, optional cross-validation outputs, 
  # the importance table, and the combined confusion matrix.
  return(list(p1, p2, prfcv, rfcvtable, a3, pn))
}


#####################################################################################
Micro.rfcv <- function(otu = NULL, tax = NULL, map = NULL, tree = NULL,
                       ps = NULL, group = "Group", 
                       optimal = 20, nrfcvnum = 5) {
  
  # Process data
  ps <- ggClusterNet::inputMicro(otu, tax, map, tree, ps, group = group)
  mapping <- as.data.frame(phyloseq::sample_data(ps))
  otutab  <- as.data.frame(ggClusterNet::vegan_otu(ps))
  
  # Set classification information.
  otutab$group <- factor(mapping[[group]])
  colnames(otutab) <- gsub("-", "_", colnames(otutab))
  
  # Prepare for cross-validation: remove the grouping column.
  n <- ncol(otutab) - 1
  myotutab_t <- otutab[ , 1:n]
  
  # Initial random seed for rfcv.
  set.seed(315)
  result <- rfcv(myotutab_t, otutab$group, cv.fold = 5, scale = "log", step = 0.9)
  
  # Initialize a data frame to collect cross-validation errors.
  error.cv <- data.frame(num = result$n.var, error.1 = result$error.cv)
  for (i in 316:(315 + nrfcvnum)) {
    set.seed(i)
    tmp <- rfcv(myotutab_t, otutab$group, cv.fold = 5, scale = "log", step = 0.9)
    error.cv <- cbind(error.cv, tmp$error.cv)
  }
  n.var <- error.cv$num
  error.cv <- error.cv[ , 2:(nrfcvnum + 1)]
  colnames(error.cv) <- paste0("err.", 1:nrfcvnum)
  
  err.mean <- apply(error.cv, 1, mean)
  allerr <- data.frame(num = n.var, err.mean = err.mean, error.cv)
  
  data <- tidyr::gather(allerr, key = "group", value = "value", -num)
  
  # Plot the cross-validation error vs. number of features.
  p <- ggplot() +
    geom_line(data = data, aes(x = num, y = value, group = group), colour = "grey") +
    geom_line(aes(x = allerr$num, y = allerr$err.mean), colour = "black") +
    coord_trans(x = "log2") +
    scale_x_continuous(breaks = c(1, 2, 5, 10, 20, 30, 50, 100, 200)) +
    labs(title = paste("Training set (n =", dim(otutab)[1], ")"),
         x = "Number of features",
         y = "Cross-validation error rate") +
    annotate("text", x = optimal, y = max(allerr$err.mean), 
             label = paste("optimal =", optimal))
  
  return(list(p, data, allerr))
}


###################################################################################################################

MicroRoc <- function(otu = NULL, tax = NULL, map = NULL, tree = NULL,
                     ps = NULL, group = "Group", repnum = 5) {
  
  # Extract sample data and OTU table.
  mapping <- as.data.frame(phyloseq::sample_data(ps))
  otutab <- as.data.frame(t(ggClusterNet::vegan_otu(ps)))
  colnames(otutab) <- gsub("-", "_", colnames(otutab))
  
  # Prepare test data: transpose so that samples are rows.
  test <- as.data.frame(t(otutab))
  test$OTUgroup <- factor(mapping[[group]])
  test <- dplyr::select(test, OTUgroup, dplyr::everything())
  
  # Create cross-validation folds.
  folds <- caret::createFolds(y = test$OTUgroup, k = repnum)
  n <- nrow(test)
  classes <- levels(test$OTUgroup)
  numClasses <- length(classes)
  
  # Initialize matrices to store predicted probabilities.
  pred_rf <- matrix(NA, nrow = n, ncol = numClasses)
  colnames(pred_rf) <- classes
  
  pred_svm <- matrix(NA, nrow = n, ncol = numClasses)
  colnames(pred_svm) <- classes
  
  pred_glm <- matrix(NA, nrow = n, ncol = numClasses)
  colnames(pred_glm) <- classes
  
  # Cross-validation loop for each model.
  for (i in seq_len(repnum)) {
    test_idx <- folds[[i]]
    train_data <- test[-test_idx, ]
    test_data  <- test[test_idx, ]
    
    # ----- Random Forest -----
    model_rf <- randomForest::randomForest(OTUgroup ~ ., data = train_data, 
                                           importance = TRUE, proximity = TRUE)
    pred_probs_rf <- predict(model_rf, newdata = test_data, type = "prob")
    pred_rf[test_idx, ] <- pred_probs_rf
    
    # ----- SVM -----
    model_svm <- e1071::svm(OTUgroup ~ ., data = train_data, probability = TRUE)
    pred_svm_obj <- predict(model_svm, newdata = test_data, probability = TRUE)
    pred_probs_svm <- attr(pred_svm_obj, "probabilities")
    pred_probs_svm <- pred_probs_svm[, classes, drop = FALSE]
    pred_svm[test_idx, ] <- pred_probs_svm
    
    # ----- GLM via multinom (nnet package) -----
    model_glm <- nnet::multinom(OTUgroup ~ ., data = train_data, trace = FALSE)
    pred_probs_glm <- predict(model_glm, newdata = test_data, type = "probs")
    if (is.vector(pred_probs_glm)) {
      pred_probs_glm <- matrix(pred_probs_glm, ncol = numClasses)
      colnames(pred_probs_glm) <- classes
    }
    pred_glm[test_idx, ] <- pred_probs_glm
  }
  
  # Compute multi-class ROC AUC using pROC's multiclass.roc().
  roc_rf <- pROC::multiclass.roc(response = test$OTUgroup, predictor = pred_rf)
  auc_rf <- roc_rf$auc
  
  roc_svm <- pROC::multiclass.roc(response = test$OTUgroup, predictor = pred_svm)
  auc_svm <- roc_svm$auc
  
  roc_glm <- pROC::multiclass.roc(response = test$OTUgroup, predictor = pred_glm)
  auc_glm <- roc_glm$auc
  
  auc_df <- data.frame(
    Model = c("Random Forest", "SVM", "GLM"),
    AUC = c(as.numeric(auc_rf), as.numeric(auc_svm), as.numeric(auc_glm))
  )
  
  # Return AUC values and prediction matrices for further analysis.
  return(list(
    AUC = auc_df,
    pred_rf = pred_rf,
    pred_svm = pred_svm,
    pred_glm = pred_glm
  ))
}


##################################################################################"

# (Optional) Subset or filter the phyloseq object if desired.
ps <- ps %>%
  subset_samples(Group %in% c("CC after treatment", "Control", "Precancer")) %>%
  filter_OTU_ps(300)

# (A) Run multi-class ROC analysis.
roc_result <- MicroRoc(ps = ps, group = "Group", repnum = 5)

# Extract AUC values and prediction data.
auc_values <- roc_result$AUC
# For demonstration, here we save the Random Forest prediction probabilities.
auc_data <- roc_result$pred_rf

# Write CSV files.
filename <- paste(matpath, "/three_method_AUCvalue.csv", sep = "")
write.csv(auc_values, filename, quote = FALSE)

filename <- paste(matpath, "/three_method_AUCdata.csv", sep = "")
write.csv(auc_data, filename, quote = FALSE)

# (B) Save the ROC plot.
# NOTE: In multi-class ROC the plot is less straightforward.
# If you have created a custom ROC plot (object 'p') from one of your analyses, save it:
filename <- paste(matpath, "/three_method_AUC_plot.pdf", sep = "")
ggsave(filename, p, width = 8, height = 8)

filename <- paste(matpath, "/three_method_AUC_plot.jpg", sep = "")
ggsave(filename, p, width = 8, height = 8)

# (C) Run the full Random Forest analysis including cross-validation.
mapping <- as.data.frame(phyloseq::sample_data(ps))
ps_rela <- ps

result <- MicroRF(ps = ps,
                  group = "Group",
                  optimal = 40, rfcv = TRUE, nrfcvnum = 5,
                  min = -1, max = 5)
# Display the “fire bar” plot (first output) with your custom theme.
p <- result[[1]] + mytheme1
print(p)
