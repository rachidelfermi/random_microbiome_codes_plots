library(readr)
library(ggpicrust2)
library(tibble)
library(tidyverse)
library(ggprism)
library(patchwork)
library(GGally)
library(ANCOMBC)
library(dplyr)
# --- Load required libraries ---
library(phyloseq)
path<-"/home/bio/Genomics/dada2_github/soukaina_pasteur_salsabil/results_merge" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()

result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
funcpath <- paste(result_path,"Tax4Fun2/",sep = "")
fs::dir_create(funcpath)

metadata <-
  read_delim(
    "Metadata_AD.csv",
    delim = ";",
    escape_double = FALSE,
    trim_ws = TRUE
  )
metadata$Groups <- metadata$ExperimentalGroup 

# 2. Load KO table from Tax4Fun2 (counts, not relative)
ko_counts <- read_delim(
  paste0(funcpath,"functional_prediction_counts.txt"),
  delim = "\t",
  escape_double = FALSE,
  trim_ws = TRUE
)

# Check structure
head(ko_counts[, 1:5])
# 3. Set KO as rownames
ko_mat <- as.data.frame(ko_counts)
rownames(ko_mat) <- ko_mat$KO
ko_mat$KO <- NULL

# 4. Remove 'X' prefix from column names if present
colnames(ko_mat) <- gsub("^X", "", colnames(ko_mat))
ko_mat <- ko_mat[, !colnames(ko_mat) %in% c("description", "level1", "level2", "level3")]

# 1. Replace '.' with '-' in KO table column names
colnames(ko_mat) <- gsub("\\.", "-", colnames(ko_mat))

# 5. Match sample IDs to metadata and rename columns

# Check that metadata has a mapping column
# Example: metadata has columns SampleID and UserCode
# (Change these names if yours differ)
stopifnot("SampleID" %in% colnames(metadata))
stopifnot("GroupCode" %in% colnames(metadata))

# Create a named vector: names = old sample IDs, values = new names
rename_vector <- setNames(metadata$GroupCode, metadata$SampleID)

# Rename columns in KO table
colnames(ko_mat) <- rename_vector[colnames(ko_mat)]

# Also replace rownames in metadata to GroupCode (optional)
rownames(metadata) <- metadata$GroupCode


# ─────────────────────────────────────────────────────────────
# 6. Filter metadata and KO table for target body sites (gut & tongue)
# ─────────────────────────────────────────────────────────────
# Keep only gut and tongue

# Subset ko_mat to match filtered metadata
ko_mat <- ko_mat[, colnames(ko_mat) %in% rownames(metadata)]

# Reorder ko_mat columns to match metadata order
ko_mat <- ko_mat[, rownames(metadata)]

# ─────────────────────────────────────────────────────────────
# 7. Differential Abundance Analysis with ALDEx2
# ─────────────────────────────────────────────────────────────
set.seed(42)

ko_AlDEx <- pathway_daa(
  abundance = ko_mat,
  metadata = metadata,
  group = "Groups", 
  daa_method = "ALDEx2"
)

ko_AlDEx %>% head()

ko_AlDEx %>% tail()
# Use Wilcoxon rank test only
ko_AlDEx_df <- ko_AlDEx[ko_AlDEx$method == "ALDEx2_Wilcoxon rank test", ]

# ─────────────────────────────────────────────────────────────
# 8. Annotate KO with KEGG pathway info
# ─────────────────────────────────────────────────────────────
ko_annotation <- pathway_annotation(
  pathway = "KO",
  daa_results_df = ko_AlDEx_df,
  ko_to_kegg = TRUE,
  p_cutoff = 0.1  # Less strict threshold
)

# Save table
write_csv(ko_annotation, paste0(funcpath, "ko_annotation_ALDEx2.csv"))

# ─────────────────────────────────────────────────────────────
# 9. Plot top 30 KOs by p_adjust (errorbar)
# ─────────────────────────────────────────────────────────────
Top30 <- ko_annotation %>% arrange(p_adjust) %>% slice_head(n = 30)
ko_mat_top30 <- ko_mat[rownames(ko_mat) %in% Top30$feature, ]

errorbar_plot <- pathway_errorbar(
  abundance = ko_mat_top30,
  daa_results_df = Top30,
  Group = metadata$body.site,
  ko_to_kegg = TRUE,
  p_values_threshold = 0.05,
  order = "pathway_class",
  p_value_bar = TRUE
)

# Save plot
ggsave(filename = paste0(funcpath, "ALDEx2_errorbar_top30.pdf"),
       plot = errorbar_plot, width = 10, height = 6)

# ─────────────────────────────────────────────────────────────
# 10. PCA plot of top 30 KOs
# ─────────────────────────────────────────────────────────────
pca_plot <- pathway_pca(
  abundance = ko_mat_top30,
  metadata = metadata,
  group = "body.site"
)

# Save PCA plot
ggsave(filename = paste0(funcpath, "ALDEx2_PCA_top30.pdf"),
       plot = pca_plot, width = 8, height = 6)


#####################################################################"




dds <- DESeqDataSetFromMatrix(
  countData = round(ko_mat),         # Must be integer counts
  colData = metadata,
  design = ~ Groups                  # Replace 'Groups' with your actual column name
)

dds <- dds[rowSums(counts(dds)) > 5, ]

# 7. Run DESeq2
dds <- DESeq(dds)


res <- results(dds, contrast = c("Groups", "Alzheimer", "Control"))

# 9. Convert to data frame and clean
res_df <- as.data.frame(res)
res_df$feature <- rownames(res_df)
# View results
head(res_df)
library(dplyr)

# Filter significant KOs (FDR < 0.1) and clean
res_plot <- res_df %>%
  filter(padj < 1) %>%
  mutate(
    KO = gsub("^ko", "K", feature),
    Direction = ifelse(log2FoldChange > 0, "Alzheimer", "Control"),
    CI_low = log2FoldChange - 1.96 * lfcSE,
    CI_high = log2FoldChange + 1.96 * lfcSE
  ) %>%
  arrange(desc(abs(log2FoldChange)))

# Take top 20 by effect size
res_plot_top <- res_plot %>% slice_max(order_by = abs(log2FoldChange), n = 20)

ggplot(res_plot_top, aes(x = log2FoldChange, y = reorder(KO, log2FoldChange))) +
  geom_point(aes(color = Direction), size = 3) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("Alzheimer" = "firebrick", "Control" = "steelblue")) +
  labs(
    title = "STAMP-style KO Plot (DESeq2)",
    x = "Log2 Fold Change (Alzheimer vs Control)",
    y = "KEGG Ortholog (KO)"
  ) +
  theme_minimal(base_size = 14)

#_______________________________________________________________________
######
###### using ANCOM-BC 
#####
#_______________________________________________________________________

# ─── Filter out KOs with zero variance ─────────────────────────────

# Keep only KOs with variance > 0
ko_mat_filtered <- ko_mat[apply(ko_mat, 1, var) > 1, ]

# ─── Create OTU table (KO counts) ──────────────────────────────────
otu_table_ko <- otu_table(as.matrix(ko_mat_filtered), taxa_are_rows = TRUE)

# ─── Dummy taxonomy table ──────────────────────────────────────────
tax_dummy <- tax_table(matrix("unclassified", nrow = nrow(ko_mat_filtered), ncol = 1))
rownames(tax_dummy) <- rownames(ko_mat_filtered)
colnames(tax_dummy) <- "KO"

# ─── Convert metadata from tibble to data.frame ────────────────────
metadata_df <- as.data.frame(metadata)

# Set rownames to match KO matrix column names
rownames(metadata_df) <- metadata_df$GroupCode  # Or use SampleID if that's what ko_mat columns are

# ─── Create sample_data ────────────────────────────────────────────
sample_data_ko <- sample_data(metadata_df)

# Sanity check: sample names must match
stopifnot(identical(rownames(metadata_df), colnames(ko_mat_filtered)))

# ─── Create phyloseq object ────────────────────────────────────────
ps_ko <- phyloseq(otu_table_ko, tax_dummy, sample_data_ko)

zero_var_kos <- c("K00555", "K03124", "K20847", "K21154", "K22684")

# Remove them from the phyloseq object
ps_ko_filtered <- prune_taxa(!taxa_names(ps_ko) %in% zero_var_kos, ps_ko)


# Run ANCOM-BC2 with your KO data in a phyloseq object
set.seed(123)

ancom_ko <- ancombc2(
  data = ps_ko,                 # Your phyloseq object containing KO count matrix and metadata
  
  tax_level = NULL,             # Set to NULL because you're working with KO functions, not taxonomic levels like "Genus" or "Family"
  
  fix_formula = "Groups",       # This is your fixed effect (the main variable of interest: Alzheimer vs Control)
  rand_formula = NULL,          # No random effects (e.g., subject ID for repeated measures) in your dataset, so set to NULL
  
  group = "Groups",             # Grouping variable used for pairwise comparisons (must match a column in your sample metadata)
  
  p_adj_method = "fdr",        # Method to adjust p-values; "holm" is conservative and controls family-wise error rate
  # You could use "fdr" (Benjamini-Hochberg) for more discoveries (less conservative)
  
  prv_cut = 0.4,               # Prevalence filter: remove features (KOs) present in <10% of samples
  lib_cut = 500,               # Filter out samples with fewer than 1000 total counts
  s0_perc = 0.05,               # Percentage of smallest standard errors used for variance shrinkage (stabilizes effect sizes)
  
  struc_zero = TRUE,            # Detect structural zeros (KOs completely missing in one group but not the other) — useful for sparse data
  neg_lb = TRUE,                # Apply a lower bound on test statistics to avoid inflation of false positives
  
  alpha = 0.05,                 # Significance threshold (used for adjusted p-values)
  
  global = TRUE,                # Perform a global test (e.g., overall difference between all groups if >2)
  pairwise = TRUE,              # Perform pairwise comparisons between groups (here: Alzheimer vs Control)
  dunnet = TRUE,                # If >2 groups, compare all others to a reference group (uses Dunnett's test logic)
  trend = FALSE,                # Set to FALSE since you're not modeling a continuous trend (e.g., dose or time)
  iter_control = list(          # Settings for outer loop (Newton-Raphson)
    tol = 1e-2,                 # Convergence tolerance
    max_iter = 50,              # Maximum number of iterations
    verbose = TRUE              # Print messages during iterations
  ),
  em_control = list(            # Settings for internal Expectation-Maximization loop
    tol = 1e-5,
    max_iter = 100
  ),
  mdfdr_control = list(         # Settings for multiple testing correction with resampling
    fwer_ctrl_method = "holm",  # Method for controlling the Family-Wise Error Rate (FWER)
    B = 100                     # Number of resampling replicates; increase for stability if needed
  ),
  lme_control = lme4::lmerControl(),  # Control settings for linear mixed-effect models (not used here since rand_formula = NULL)
  n_cl = 2,                     # Number of parallel threads (set higher if you’re on HPC or multi-core machine)
  verbose = TRUE                # Print progress to the console
)





# Extract results
res_df <- ancom_ko$res
names(res_df)

res_ko <- tibble(
  feature = res_df$taxon,
  log2FoldChange = res_df$`lfc_GroupsControl`,
  SE = res_df$`se_GroupsControl`,
  p_val = res_df$`p_GroupsControl`,
  padj = res_df$`q_GroupsControl`,
  diff_abn = res_df$`diff_GroupsControl`
) %>%
  mutate(
    Direction = case_when(
      diff_abn & log2FoldChange > 0 ~ "Control",
      diff_abn & log2FoldChange < 0 ~ "Alzheimer",
      TRUE ~ "NS"
    ),
    CI_low = log2FoldChange - 1.96 * SE,
    CI_high = log2FoldChange + 1.96 * SE
  )

res_ko %>%
  filter(diff_abn == TRUE) %>%
  arrange(padj) 


readr::write_csv(res_ko, paste0(funcpath, "ANCOMBC2_KO_results_cleaned.csv"))
#--------------
  
# Total abundance per KO
top30_features <- names(sort(rowSums(ko_mat), decreasing = TRUE))[1:30]


# Clean ancombc2 result
res_df <- ancom_ko$res

res_ko <- tibble(
  feature = res_df$taxon,
  log2FoldChange = res_df$`lfc_GroupsControl`,
  SE = res_df$`se_GroupsControl`,
  p_val = res_df$`p_GroupsControl`,
  padj = res_df$`q_GroupsControl`,
  diff_abn = res_df$`diff_GroupsControl`
)

# Filter to top 30 most abundant
res_top30 <- res_ko %>% filter(feature %in% top30_features)

library(ggpicrust2)

ko_annotation_top30 <- pathway_annotation(
  pathway = "KO",
  daa_results_df = res_top30,  # Now has log2FC, p_val, padj
  ko_to_kegg = TRUE
)

# Save to CSV
write.csv(ko_annotation_top30, paste0(funcpath, "ancom_top30_abundant_KOs_annotated.csv"), row.names = FALSE)
