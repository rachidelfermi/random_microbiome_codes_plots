library(microbiomeSeq)

physeq_obj <- readRDS("not_merger_phyloseq/phyloseq_Searsia_tripartita.rds")

plant_name <- "Searsia_tripartita" 
gnum <- phyloseq::sample_data(ps)$Site %>% unique() %>% length()
# Remove samples with zero ASV counts
ps <- prune_samples(sample_sums(physeq_obj) > 10, physeq_obj)
env_data <-read.csv("env_metadata.csv",sep = "\t" , check.names = FALSE)
env <- env_data %>%
  column_to_rownames(var = "SampleID") %>%
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))


map = phyloseq::sample_data(ps)
otu_samples <- phyloseq::sample_names(ps)  # or `rownames(otu_table(ps))` if needed
env <- env[rownames(env) %in% otu_samples, ]
env <- env[match(otu_samples, rownames(env)), ]
data <- map %>%
  as_tibble(rownames = "SampleID") %>%
  select(SampleID, Site) %>%
  inner_join(
    env %>% as_tibble(rownames = "SampleID"),
    by = "SampleID"
  ) 
data <- as.data.frame(data)       # Convert tibble to a regular data frame if needed
rownames(data) <- data$SampleID     # Set rownames from the 'SampleID' column
data$SampleID <- NULL               # Remove the SampleID column to avoid duplication
phyloseq::sample_data(ps) <- data

library(phyloseq)
library(dplyr)
library(tibble)
library(psych)
library(pheatmap)
library(microbiomeSeq)
??microbiomeSeq
env.taxa.cor <- microbiomeSeq::taxa.env.correlation(ps, grouping_column="Site", method="pearson", pvalue.threshold=0.05,
                                     padjust.method="BH", adjustment=5, num.taxa=50, select.variables=NULL)
p <- plot_taxa_env(env.taxa.cor)
print(p)
# 1. Agglomerate to Family level
ps_family <- tax_glom(ps, taxrank = "Family")

# 2. Transform to relative abundance
ps_family_rel <- transform_sample_counts(ps_family, function(x) x / sum(x))

# 3. Get top 20 most abundant families
top_families <- names(sort(taxa_sums(ps_family_rel), decreasing = TRUE))[1:20]
ps_top <- prune_taxa(top_families, ps_family_rel)

# 4. Extract abundance data (samples as rows)
abund_df <- as.data.frame(t(otu_table(ps_top)))

# 5. Extract metadata and select numeric environmental variables
env_df <- as(sample_data(ps_top), "data.frame")
env_numeric <- env_df %>% select(where(is.numeric))

# 6. Ensure rows match
abund_df <- abund_df[rownames(env_numeric), ]

# 7. Remove columns with zero variance
abund_df <- abund_df[, apply(abund_df, 2, var) > 0, drop = FALSE]
env_numeric <- env_numeric[, apply(env_numeric, 2, var) > 0, drop = FALSE]

# 8. Correlation analysis
cor_result <- psych::corr.test(env_numeric, abund_df, method = "spearman", adjust = "fdr")

cor_matrix <- cor_result$r
pval_matrix <- cor_result$p

# Optional: mask non-significant correlations
cor_matrix[pval_matrix > 0.05] <- NA



pheatmap(cor_matrix,
         display_numbers = TRUE,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Spearman Correlation: Env Variables vs Top 20 Families")


# 1. Remove ASVs (columns) with all NA correlations
cor_matrix_filtered <- cor_matrix[, colSums(!is.na(cor_matrix)) > 0]
pval_matrix_filtered <- pval_matrix[, colnames(cor_matrix_filtered)]

# 2. Create significance stars matrix
stars_matrix <- matrix("", nrow = nrow(pval_matrix_filtered), ncol = ncol(pval_matrix_filtered))
rownames(stars_matrix) <- rownames(pval_matrix_filtered)
colnames(stars_matrix) <- colnames(pval_matrix_filtered)

stars_matrix[pval_matrix_filtered <= 0.05] <- "*"
stars_matrix[pval_matrix_filtered <= 0.01] <- "**"
stars_matrix[pval_matrix_filtered <= 0.001] <- "***"

# Combine stars with correlation values
text_matrix <- matrix(NA, nrow = nrow(cor_matrix_filtered), ncol = ncol(cor_matrix_filtered))
for (i in 1:nrow(cor_matrix_filtered)) {
  for (j in 1:ncol(cor_matrix_filtered)) {
    val <- cor_matrix_filtered[i, j]
    if (!is.na(val)) {
      text_matrix[i, j] <- paste0(round(val, 2), stars_matrix[i, j])
    }
  }
}
rownames(text_matrix) <- rownames(cor_matrix_filtered)
colnames(text_matrix) <- colnames(cor_matrix_filtered)
# Use only significance stars in the text matrix (no numbers, no NA)
text_matrix_stars_only <- stars_matrix
text_matrix_stars_only[text_matrix_stars_only == ""] <- ""  # Optional: just to be clear

# Plot heatmap
pheatmap(cor_matrix_filtered,
         display_numbers = text_matrix_stars_only,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Spearman Correlation: Env Variables vs Top 20 Families")
