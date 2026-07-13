#!/usr/bin/env Rscript
############################################################
## GENUS-LEVEL CORRELATION HEATMAP
## Artemisia ITS microbiome
##
## X = Soil variables
## Y = Genus
############################################################

rm(list = ls())

############################################################
## LIBRARIES
############################################################

suppressPackageStartupMessages({
  
  library(phyloseq)
  library(tidyverse)
  library(psych)
  library(ComplexHeatmap)
  library(circlize)
  library(fs)
  library(glue)
  
})

############################################################
## PATHS
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"

setwd(base_path)

ps_file  <- "phyloseq_ITS.rds"

env_file <- "Metafile_Artemisia_combined.csv"

res_path <- file.path(
  base_path,
  "result_and_plot",
  "Correlation_Taxonomy2"
)

dir_create(res_path)

############################################################
## LOAD PHYLOSEQ
############################################################

message("Reading phyloseq...")

ps <- readRDS(ps_file)

############################################################
## REMOVE EMPTY TAXA
############################################################

ps <- prune_taxa(
  
  taxa_sums(ps) > 0,
  
  ps
  
)

############################################################
## REMOVE EMPTY SAMPLES
############################################################

ps <- prune_samples(
  
  sample_sums(ps) > 0,
  
  ps
  
)

############################################################
## REMOVE BULK (<3 replicates)
############################################################

meta <- data.frame(
  sample_data(ps),
  check.names = FALSE
)

rep_counts <- meta %>%
  count(sample_type)

print(rep_counts)

low_rep <- rep_counts %>%
  filter(n < 3) %>%
  pull(sample_type)

if(length(low_rep) > 0){
  
  message("Removing:")
  
  print(low_rep)
  
  keep <- rownames(meta)[
    !(meta$sample_type %in% low_rep)
  ]
  
  ps <- prune_samples(
    keep,
    ps
  )
  
}

############################################################
## LOAD ENVIRONMENTAL DATA
############################################################

env_data <- read.csv(
  
  env_file,
  
  stringsAsFactors = FALSE,
  
  check.names = FALSE
  
)

############################################################
## MATCH SAMPLES
############################################################

meta <- data.frame(
  sample_data(ps),
  check.names = FALSE
)

meta$Sample <- rownames(meta)

env_data$Sample <- trimws(env_data$Sample)

meta$Sample <- trimws(meta$Sample)

common_samples <- intersect(
  
  meta$Sample,
  
  env_data$Sample
  
)

meta <- meta %>%
  
  filter(
    Sample %in% common_samples
  )

ps <- prune_samples(
  
  meta$Sample,
  
  ps
  
)

############################################################
## REORDER ENVIRONMENTAL TABLE
############################################################

env_data <- env_data[
  match(
    meta$Sample,
    env_data$Sample
  ),
]

############################################################
## KEEP NUMERIC VARIABLES
############################################################

soil_numeric <- env_data %>%
  
  select(
    
    where(is.numeric)
    
  )

############################################################
## SCALE
############################################################

soil_scaled <- as.data.frame(
  
  scale(soil_numeric)
  
)

message("")

message("Environmental data ready.")

############################################################
## HARMONIZE TAXONOMY
############################################################

tax_df <- as.data.frame(
  tax_table(ps)
)

tax_df$Genus <- as.character(
  tax_df$Genus
)

tax_df$Genus[
  is.na(tax_df$Genus) |
    tax_df$Genus == ""
] <- "Unknown"

dup_genera <- unique(
  tax_df$Genus[
    duplicated(tax_df$Genus)
  ]
)

for(g in dup_genera){
  
  idx <- which(
    tax_df$Genus == g
  )
  
  ref_row <- tax_df[idx[1], ]
  
  tax_df[
    idx,
    c(
      "Kingdom",
      "Phylum",
      "Class",
      "Order",
      "Family"
    )
  ] <-
    ref_row[
      c(
        "Kingdom",
        "Phylum",
        "Class",
        "Order",
        "Family"
      )
    ]
  
}

tax_table(ps) <- as.matrix(
  tax_df
)

############################################################
## AGGLOMERATE TO GENUS
############################################################

ps_genus <- tax_glom(
  ps,
  taxrank = "Genus"
)

############################################################
## USE GENUS AS TAXA NAME
############################################################

genus_names <- as.character(
  tax_table(ps_genus)[,"Genus"]
)

genus_names[
  is.na(genus_names) |
    genus_names == ""
] <- "Unknown"

genus_names <- make.unique(
  genus_names
)

taxa_names(ps_genus) <- genus_names

############################################################
## REMOVE UNKNOWN
############################################################

ps_genus <- prune_taxa(
  
  !grepl(
    "^Unknown",
    taxa_names(ps_genus)
  ),
  
  ps_genus
  
)

############################################################
## TOP GENERA
############################################################

top_taxa <- names(
  
  sort(
    
    taxa_sums(ps_genus),
    
    decreasing = TRUE
    
  )
  
)[
  
  seq_len(
    
    min(
      20,
      ntaxa(ps_genus)
    )
    
  )
  
]

ps_top <- prune_taxa(
  
  top_taxa,
  
  ps_genus
  
)

############################################################
## OTU TABLE
############################################################

otu_mat <- as.data.frame(
  
  t(
    
    otu_table(ps_top)
    
  )
  
)

############################################################
## SPEARMAN CORRELATION
############################################################

cor_res <- psych::corr.test(
  
  soil_scaled,
  
  otu_mat,
  
  method = "spearman",
  
  adjust = "fdr"
  
)

############################################################
## MATRICES
############################################################

cor_mat <- t(
  cor_res$r
)

p_mat <- t(
  cor_res$p
)

############################################################
## SIGNIFICANCE
############################################################

stars <- matrix(
  
  "",
  
  nrow = nrow(p_mat),
  
  ncol = ncol(p_mat)
  
)

stars[p_mat < 0.05]  <- "*"

stars[p_mat < 0.01]  <- "**"

stars[p_mat < 0.001] <- "***"

message("")

message("Correlation matrices ready.")

############################################################
## HEATMAP COLORS
############################################################

col_fun <- colorRamp2(
  c(-1, 0, 1),
  c("#A50026", "white", "#313695") 
)

############################################################
## ITALIC GENUS LABELS
############################################################

rownames(cor_mat) <- paste0(

  rownames(cor_mat)

)

############################################################
## HEATMAP
############################################################
ht <- Heatmap(
  
  cor_mat,
  
  ##########################################################
  ## Legend
  ##########################################################
  
  name = "Spearman\nRho",
  
  ##########################################################
  ## Colours
  ##########################################################
  
  col = col_fun,
  
  ##########################################################
  ## Clustering
  ##########################################################
  
  cluster_rows = TRUE,
  
  cluster_columns = FALSE,
  
  ##########################################################
  ## Titles
  ##########################################################
  
  row_title = "Genus",
  
  column_title = "Soil variables",
  
  row_title_gp = gpar(
    fontsize = 17,
    fontface = "bold"
  ),
  
  column_title_gp = gpar(
    fontsize = 17,
    fontface = "bold"
  ),
  
  ##########################################################
  ## Labels
  ##########################################################
  
  row_names_gp = gpar(
    fontsize = 13,
    fontface = 4      # bold italic
  ),
  
  column_names_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  
  ##########################################################
  ## Heatmap body
  ##########################################################
  
  rect_gp = gpar(
    col = "white",
    lwd = 1
  ),
  
  ##########################################################
  ## Significance stars
  ##########################################################
  
  cell_fun = function(
    j,
    i,
    x,
    y,
    width,
    height,
    fill
  ){
    
    if(stars[i,j] != ""){
      
      grid.text(
        
        stars[i,j],
        
        x,
        
        y,
        
        gp = gpar(
          fontsize = 11,
          fontface = "bold"
        )
        
      )
      
    }
    
  },
  
  ##########################################################
  ## Legend formatting
  ##########################################################
  
  heatmap_legend_param = list(
    
    title_gp = gpar(
      fontsize = 15,
      fontface = "bold"
    ),
    
    labels_gp = gpar(
      fontsize = 12
    ),
    
    legend_height = unit(55, "mm")
    
  )
  
)

############################################################
## PDF
############################################################

pdf(
  
  file.path(
    res_path,
    "Genus_Soil_Correlation11.pdf"
  ),
  
  width = 10,
  
  height = 9
  
)

draw(ht)

dev.off()

############################################################
## PNG
############################################################

png(
  
  file.path(
    res_path,
    "Genus_Soil_Correlation.png"
  ),
  
  width = 10,
  
  height = 9,
  
  units = "in",
  
  res = 600
  
)

draw(ht)

dev.off()

############################################################
## TIFF
############################################################

tiff(
  
  file.path(
    res_path,
    "Genus_Soil_Correlation.tiff"
  ),
  
  width = 10,
  
  height = 9,
  
  units = "in",
  
  res = 600,
  
  compression = "lzw"
  
)

draw(ht)

dev.off()

############################################################
## SAVE OBJECTS
############################################################

saveRDS(
  
  ht,
  
  file.path(
    res_path,
    "Genus_Soil_Correlation.rds"
  )
  
)

write.csv(
  
  cor_mat,
  
  file.path(
    res_path,
    "Correlation_matrix.csv"
  )
  
)

write.csv(
  
  p_mat,
  
  file.path(
    res_path,
    "Pvalue_matrix.csv"
  )
  
)

message("")
message("Correlation heatmap completed.")

