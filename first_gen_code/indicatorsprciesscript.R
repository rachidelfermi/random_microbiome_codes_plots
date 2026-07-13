library(phyloseq)
library(microbiome)
library(tidyverse)
# Subset by type
library(phyloseq)
library(indicspecies)
library(microeco) # optional wrapper for some methods
# Set paths
path<-"/home/bio/Genomics/dada2_github/prof_hirich_asari/anas_its_results/Anas_ITS/results" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps1 <- base::readRDS("phyloseq_obj_anas.rds")

# Extract taxonomy table as data.frame
tax <- as.data.frame(tax_table(ps1))

# Identify taxa to keep (Phylum not NA and not empty "")
keep_taxa <- !is.na(tax$Phylum) & tax$Phylum != ""

# Subset phyloseq object to keep only those taxa
ps1_filtered <- prune_taxa(keep_taxa, ps1)

# Check result
tax_filtered <- as.data.frame(tax_table(ps1_filtered))
table(is.na(tax_filtered$Phylum))  # Should be zero
table(tax_filtered$Phylum == "")   # Should be zero

# Save filtered object if you want
# saveRDS(ps1_filtered, "phyloseq_obj_anas_filtered.rds")
 ps1_filtered
output_dir=file.path(path, "result_and_plot", "core_output")
fs::dir_create(output_dir)


# Trim sample type labels
#sample_data(ps)$Type <- trimws(sample_data(ps)$Type)
unique(sample_data(ps1_filtered)$Site)
sample_data(ps1_filtered)$group <- sample_data(ps1_filtered)$Site
sp="m_"
ps <- ps1_filtered
#ps <- subset_samples(ps1, Type == sp)

asv_table <- t(otu_table(ps))
meta <- as(sample_data(ps), "data.frame")


# Replace 'Sample_type' with the correct column from your metadata if needed:
print(colnames(meta))  # helps you pick the right grouping column
groups <- meta$group

# Confirm groups are valid
cat("Sample counts per group:\n")
print(table(groups))


indval_result <- multipatt(asv_table, groups, func = "IndVal.g", duleg = TRUE, control = how(nperm = 999))


summary_res <- summary(indval_result, indvalcomp = TRUE)


indicator_df <- as.data.frame(indval_result$sign)
indicator_df$ASV <- rownames(indicator_df)


indicator_df <- indicator_df[indicator_df$p.value <= 0.05, ]


if (nrow(indicator_df) == 0) {
  stop("❌ No significant indicator ASVs (p <= 0.05) found. Check your grouping or relax the threshold.")
}


mean_abund <- colMeans(asv_table) * 100  # as %
indicator_df$Mean_Abundance <- mean_abund[indicator_df$ASV]


tax <- as(phyloseq::tax_table(ps), "matrix")
tax_df <- as.data.frame(tax)
tax_df$ASV <- rownames(tax_df)
indicator_df <- dplyr::left_join(indicator_df, tax_df, by = "ASV")


index_to_group <- data.frame(
  index = unique(indicator_df$index),
  Sample_type = levels(factor(groups))[unique(indicator_df$index)]
)
indicator_df <- dplyr::left_join(indicator_df, index_to_group, by = "index")

library(openxlsx)
write.xlsx(indicator_df, paste0(sp,"_indicator_asvs.xlsx"), rowNames = FALSE)
cat("✅ indicator_asvs_final.xlsx generated successfully!\n")



