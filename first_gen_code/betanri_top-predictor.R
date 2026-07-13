
## =====================================================
## Community assembly analysis (βNTI-based) – Fig. 5a–d
## =====================================================
library(phyloseq)
library(microeco)
library(tidyverse)
library(vegan)
library(picante)
library(ggpubr)
library(rstatix)
library(randomForest)

set.seed(123)

## =========================
## 1) Load data
## =========================
setwd("/home/bio/Genomics/dada2_github/salma_data_harmala")

ps <- readRDS("phyloseq_obj_Salma-all.rds")
phy_tree(ps) <- read.tree("iqtree_quick_all.treefile")

mt <- phyloseq2meco(ps)
dataset <- if (inherits(mt, "microtable")) mt else mt$microtable
dataset$tidy_dataset()

# make sure Group variable exists
sample_data(ps)$Group <- sample_data(ps)$Samples
dataset$sample_table$Group <- factor(dataset$sample_table$Group)
## =========================
## 2) Compute βNTI (pairwise)
## =========================
sesbetanti_each <- list()
all_groups <- levels(dataset$sample_table$Group)

for (g in all_groups) {
  cat("Computing βNTI for group:", g, "\n")
  tn <- trans_nullmodel$new(dataset, group = "Group",
                            select_group = g, filter_thres = 0.0005)
  tn$cal_ses_betamntd(runs = 500, abundance.weighted = TRUE)
  sesbetanti_each[[g]] <- tn$res_ses_betamntd
}

# merge into one matrix
bnti_long <- lapply(sesbetanti_each, reshape2::melt) %>% bind_rows()
bnti_wide <- dcast(bnti_long, Var1 ~ Var2, value.var = "value")
rownames(bnti_wide) <- bnti_wide[,1]
bnti_mat <- as.matrix(bnti_wide[,-1])
diag(bnti_mat) <- 0

# align to samples
common <- intersect(rownames(dataset$sample_table), rownames(bnti_mat))
dataset$sample_table <- droplevels(dataset$sample_table[common,,drop=FALSE])
bnti_mat <- bnti_mat[common, common, drop=FALSE]
dataset$beta_diversity[["betaNTI"]] <- bnti_mat

## =========================
## 3) Assembly classification
## =========================
## --- build pairwise rows from the upper triangle (no factor issues) ---
upper_idx <- upper.tri(bnti_mat)
bnti_pairs <- tibble(
  Sample1 = rownames(bnti_mat)[row(bnti_mat)[upper_idx]],
  Sample2 = colnames(bnti_mat)[col(bnti_mat)[upper_idx]],
  bNTI    = as.numeric(bnti_mat[upper_idx])
) %>%
  mutate(
    # assign the group of Sample1 (or Sample2 – same within-group matrix)
    Group = dataset$sample_table[Sample1, "Group", drop = TRUE]
  )

## --- classify processes & summarise percentages ---
proc_df <- bnti_pairs %>%
  mutate(Process = case_when(
    bNTI >  2 ~ "Heterogeneous selection",
    bNTI < -2 ~ "Homogeneous selection",
    TRUE      ~ "Stochastic process"
  )) %>%
  # collapse both selection types into one if you want two bars
  mutate(Process2 = ifelse(Process == "Stochastic process",
                           "Stochastic process",
                           "Heterogeneous selection"))

proc_summary <- proc_df %>%
  group_by(Group, Process2) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(Percent = 100 * n / sum(n))

## --- plot (now it will show) ---
p_a <- ggplot(proc_summary, aes(x = Group, y = Percent, fill = Process2)) +
  geom_col(color = "black", width = 0.6) +
  scale_fill_manual(
    values = c("Stochastic process" = "#009688",
               "Heterogeneous selection" = "#9C27B0"),
    drop = FALSE
  ) +
  labs(y = "Assembly percent (%)", x = NULL, fill = NULL) +
  theme_bw(base_size = 12) +
  theme(
    axis.title.y = element_text(face = "bold"),
    axis.text    = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.position = "right"
  )

print(p_a)
ggsave("Community_assembly.png", plot = p_a, width = 8, height = 6, dpi = 300)
ggsave("Community_assembly.jpeg", plot = p_a, width = 8, height = 6, dpi = 300)

# Or save as PDF
ggsave("Community_assembly.pdf", plot = p_a, width = 8, height = 6)

## =========================
## Fig. 5b — Predictors of βNTI ranked by importance
## =========================
suppressPackageStartupMessages({
  library(tidyverse)
  library(randomForest)
})

## --- CONFIG ---
# Choose one group to analyze (e.g., "Roots"); or set to NULL to use all samples
GROUP_FILTER <- "Soil"   # e.g., "Roots" / "Rhizosphere" / "Shoots" / "Soil" / NULL
list.files()
# Path to your environmental metadata (rows = samples; columns = predictors)
ENV_PATH <- "metadata_file_Env.csv"

## --- 1) Per-sample βNTI (mean of within-group pairs) ---
# Build upper-triangle pairs from bNTI matrix
upper_idx <- upper.tri(bnti_mat)
bnti_pairs <- tibble(
  Sample1 = rownames(bnti_mat)[row(bnti_mat)[upper_idx]],
  Sample2 = colnames(bnti_mat)[col(bnti_mat)[upper_idx]],
  bNTI    = as.numeric(bnti_mat[upper_idx])
) %>%
  # tag group from sample1 (matrix is within-group; sample1/sample2 share group)
  mutate(Group = dataset$sample_table[Sample1, "Group", drop = TRUE])

# Optional: restrict to a single group (like “root-associated” in the paper)
if (!is.null(GROUP_FILTER)) {
  bnti_pairs <- bnti_pairs %>% filter(Group == GROUP_FILTER)
}

# Collapse to per-sample mean βNTI so we can join to sample-level env metadata
bnti_sample <- bnti_pairs %>%
  pivot_longer(c(Sample1, Sample2), names_to = "Which", values_to = "Sample") %>%
  group_by(Sample) %>%
  summarise(bNTI = mean(bNTI, na.rm = TRUE), .groups = "drop")

## --- 2) Load & prep environmental data ---
env <- read.csv(ENV_PATH, row.names = 1, check.names = FALSE)

# Keep only samples present in bNTI
env <- env[intersect(rownames(env), bnti_sample$Sample), , drop = FALSE]

# Join and drop incomplete rows
dat <- bnti_sample %>%
  left_join(tibble(Sample = rownames(env)) %>% bind_cols(env), by = "Sample") %>%
  drop_na()

# Keep only numeric predictors; drop zero-variance columns
is_num <- vapply(dat, is.numeric, logical(1))
# keep bNTI + numeric env
dat_num <- dat[, c("bNTI", names(dat)[is_num & names(dat) != "bNTI"]), drop = FALSE]
# remove near-constant columns
nzv <- sapply(dat_num[-1], function(x) sd(x, na.rm = TRUE) < .Machine$double.eps)
if (any(nzv)) dat_num <- dat_num[, c(TRUE, !nzv), drop = FALSE]

# (optional) scale predictors — RF doesn’t need it, but makes importances comparable units-wise
X <- dat_num[-1]
Y <- dat_num$bNTI

## --- 3) Random Forest importance ---
set.seed(123)
rf <- randomForest(x = X, y = Y, importance = TRUE, ntree = 1000)
# Use %IncMSE as importance (more robust than node purity)
imp <- randomForest::importance(rf, type = 1)[, 1]
imp_df <- tibble(Variable = names(imp), Importance = as.numeric(imp)) %>%
  arrange(desc(Importance)) %>%
  mutate(Variable = factor(Variable, levels = rev(Variable)))

## --- 4) Plot (horizontal bars) ---
title_txt <- if (is.null(GROUP_FILTER)) {
  "Predictors of βNTI (all groups)"
} else {
  paste0("Predictors of βNTI — ", GROUP_FILTER)
}

p_5b <- ggplot(imp_df, aes(x = Variable, y = Importance)) +
  geom_col(fill = "#009688") +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(x = NULL, y = "Importance (%IncMSE)", title = title_txt) +
  theme(
    axis.title.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.text    = element_text(face = "bold")
  )

print(p_5b)
ggsave("all_betanti_predictor.png", plot = p_5b, width = 8, height = 6, dpi = 300)
ggsave("all_betanti_predictor.png.jpeg", plot = p_5b, width = 8, height = 6, dpi = 300)

# Or save as PDF
ggsave("all_betanti_predictor.png.pdf", plot = p_5b, width = 8, height = 6)

## --- 5) (Optional) Show top N predictors only ---
TOP_N <- 10
p_5b_top <- imp_df %>%
  slice_head(n = TOP_N) %>%
  ggplot(aes(x = Variable, y = Importance)) +
  geom_col(fill = "#009688") +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(x = NULL, y = "Importance (%IncMSE)",
       title = paste0(title_txt, " — Top ", TOP_N)) +
  theme(
    axis.title.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.text    = element_text(face = "bold")
  )
print(p_5b_top)
ggsave("top10_betanti_predictor.png", plot = p_5b_top, width = 8, height = 6, dpi = 300)
ggsave("top10_betanti_predictor.png.jpeg", plot = p_5b_top, width = 8, height = 6, dpi = 300)

# Or save as PDF
ggsave("top10_betanti_predictor.png.pdf", plot = p_5b_top, width = 8, height = 6)

