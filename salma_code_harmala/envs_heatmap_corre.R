############################################################
# CORRELATION HEATMAP — HARMALA
# Top Genera vs Soil Variables
############################################################

rm(list = ls())

############################################################
## LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(Hmisc)        # rcorr
  library(pheatmap)
  library(fs)
})

############################################################
## PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps_file  <- "phyloseq_harmala.rds"
env_file <- "PCC_metadata soil.csv"

out_dir <- file.path(base_path, "..", "result_and_plot", "genus_env_heatmap")
dir_create(out_dir)

############################################################
## LOAD PHYLOSEQ
############################################################
ps <- readRDS(ps_file)

# Clean metadata
meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

sample_data(ps) <- meta

# Keep Soil only
ps <- subset_samples(ps, Compartment == "Soil")
ps <- prune_samples(sample_sums(ps) > 0, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
## AGGREGATE TO GENUS
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

tax_df <- as.data.frame(phyloseq::tax_table(ps_genus))
tax_df$Genus[is.na(tax_df$Genus)] <- "Unclassified"
tax_df$Genus[tax_df$Genus == ""] <- "Unclassified"

taxa_names(ps_genus) <- make.unique(tax_df$Genus)

############################################################
## SELECT TOP 20 GENERA
############################################################
ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))

top20 <- names(sort(taxa_sums(ps_rel), decreasing = TRUE))[1:30]
ps_top <- prune_taxa(top20, ps_rel)

############################################################
## OTU MATRIX
############################################################
otu_mat <- as(otu_table(ps_top), "matrix")

if (taxa_are_rows(ps_top)) {
  otu_mat <- t(otu_mat)
}

otu_df <- as.data.frame(otu_mat)

############################################################
## LOAD ENV DATA
############################################################
env_data <- read.csv(env_file,
                     sep = "\t",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

# Remove columns with NA
env_data <- env_data[, colSums(is.na(env_data)) == 0]

# Clean column names
colnames(env_data) <- colnames(env_data) %>% trimws()

# Convert numeric
env_data <- env_data %>%
  mutate(across(
    -c(ID, Year, Compartement),
    ~ as.numeric(gsub(",", ".", .))
  ))

# Set rownames
env_data$ID <- trimws(env_data$ID)
rownames(env_data) <- env_data$ID

############################################################
## MATCH SAMPLES
############################################################
meta_df <- data.frame(sample_data(ps_top))
meta_df$Sample <- rownames(meta_df)
meta_df$ID <- trimws(meta_df$Sample)

common_ids <- intersect(meta_df$ID, rownames(env_data))

otu_df <- otu_df[meta_df$Sample[meta_df$ID %in% common_ids], ]
env_df <- env_data[common_ids, ]

# Ensure same order
env_df <- env_df[match(meta_df$ID[meta_df$ID %in% common_ids],
                       rownames(env_df)), ]

############################################################
## KEEP NUMERIC ENV
############################################################
env_numeric <- env_df %>%
  dplyr::select(where(is.numeric))

############################################################
## CORRELATION (Spearman)
############################################################
cor_mat <- matrix(NA, nrow = ncol(otu_df), ncol = ncol(env_numeric))
p_mat   <- matrix(NA, nrow = ncol(otu_df), ncol = ncol(env_numeric))

rownames(cor_mat) <- colnames(otu_df)
colnames(cor_mat) <- colnames(env_numeric)

rownames(p_mat) <- colnames(otu_df)
colnames(p_mat) <- colnames(env_numeric)

for (i in 1:ncol(otu_df)) {
  for (j in 1:ncol(env_numeric)) {
    
    test <- suppressWarnings(
      cor.test(otu_df[, i], env_numeric[, j], method = "spearman")
    )
    
    cor_mat[i, j] <- test$estimate
    p_mat[i, j]   <- test$p.value
  }
}

############################################################
## SIGNIFICANCE LABELS
############################################################
sig_mat <- matrix("", nrow = nrow(p_mat), ncol = ncol(p_mat))

sig_mat[p_mat < 0.05]  <- "*"
sig_mat[p_mat < 0.01]  <- "**"
sig_mat[p_mat < 0.001] <- "***"

rownames(sig_mat) <- rownames(cor_mat)
colnames(sig_mat) <- colnames(cor_mat)
############################################################
# SHORTEN GENUS NAMES
############################################################
rownames(cor_mat) <- ifelse(
  nchar(rownames(cor_mat)) > 25,
  
  paste0(
    substr(rownames(cor_mat), 1, 25),
    "..."
  ),
  
  rownames(cor_mat)
)

rownames(p_mat) <- rownames(cor_mat)

############################################################
# COLOR FUNCTION
############################################################
library(ComplexHeatmap)
library(circlize)
library(grid)

col_fun <- circlize::colorRamp2(
  c(-0.5, 0, 0.5),
  c("#2166AC", "white", "#B2182B")
)

############################################################
# HEATMAP OBJECT
############################################################
ht <- Heatmap(
  cor_mat,
  
  ##########################################################
  # REMOVE LEGEND TITLE
  ##########################################################
  name = NULL,
  
  ##########################################################
  # COLORS
  ##########################################################
  col = col_fun,
  
  ##########################################################
  # CLUSTERING
  ##########################################################
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  
  ##########################################################
  # SIGNIFICANCE
  ##########################################################
  cell_fun = function(j, i, x, y, w, h, fill){
    
    if(p_mat[i, j] < 0.05){
      
      grid.text(
        "*",
        x,
        y,
        gp = gpar(
          fontsize = 12,
          font = 2
        )
      )
    }
  },
  
  ##########################################################
  # LABEL STYLE
  ##########################################################
  row_names_gp = gpar(
    fontsize = 14,
    font = 4
  ),
  
  column_names_gp = gpar(
    fontsize = 14,
    font = 2
  ),
  
  ##########################################################
  # REMOVE TITLES
  ##########################################################
  column_title = NULL,
  row_title = NULL,
  
  ##########################################################
  # ROW NAME WIDTH
  ##########################################################
  row_names_max_width = unit(12, "cm"),
  
  ##########################################################
  # LEGEND
  ##########################################################
  heatmap_legend_param = list(
    
    title = NULL,
    
    labels_gp = gpar(
      fontsize = 14,
      font = 2
    ),
    
    legend_height = unit(4, "cm")
  )
)

############################################################
# DISPLAY
############################################################
draw(
  ht,
  heatmap_legend_side = "right"
)

############################################################
# SAVE
############################################################
outfile <- file.path(
  out_dir,
  "Genus_Env_Correlation.png"
)

png(
  outfile,
  width = 1800,
  height = 1200,
  res = 150
)

draw(
  ht,
  heatmap_legend_side = "right"
)

dev.off()

############################################################
# EXPORT MATRICES
############################################################
write.csv(
  cor_mat,
  file = file.path(
    out_dir,
    "Genus_Env_Correlation_matrix.csv"
  )
)

write.csv(
  p_mat,
  file = file.path(
    out_dir,
    "Genus_Env_pvalues.csv"
  )
)

cat(
  "Heatmap saved to:",
  outfile,
  "\n"
)

