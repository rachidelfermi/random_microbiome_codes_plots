#######################################################################
# ARTEMISIA ITS MICROBIOME
# ANCOMBC2 FACTORIAL ANALYSIS
#
# Question:
# Which fungal genera are associated with:
#   1. sample_type effect
#   2. species effect
#   3. species × sample_type interaction
#
# Figure 1:
#   PCoA (already done)
#
# Figure 2:
#   ANCOMBC2 interaction heatmap
#
# Outputs:
#   species_effect.csv
#   sample_type_effect.csv
#   interaction_effect.csv
#   Figure2_ANCOMBC2_Heatmap.pdf
#   Figure2_ANCOMBC2_Heatmap.jpeg
#
#######################################################################

rm(list = ls())

#######################################################################
# PACKAGES
#######################################################################
suppressPackageStartupMessages({
  
  library(phyloseq)
  library(ANCOMBC)
  library(dplyr)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(fs)
  
})

#######################################################################
# PATHS
#######################################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"

setwd(base_path)

out_dir <- file.path(
  base_path,
  "result_and_plot",
  "ANCOMBC2"
)

dir_create(out_dir)

#######################################################################
# LOAD PHYLOSEQ
#######################################################################
ps <- readRDS("phyloseq_ITS.rds")

#######################################################################
# BASIC FILTERING
#######################################################################
ps <- prune_taxa(
  taxa_sums(ps) > 0,
  ps
)

ps <- prune_samples(
  sample_sums(ps) > 0,
  ps
)

#######################################################################
# GENUS AGGREGATION
#######################################################################
ps_genus <- tax_glom(
  ps,
  taxrank = "Genus",
  NArm = FALSE
)

tax <- as.data.frame(
  tax_table(ps_genus)
)

tax$Genus <- as.character(
  tax$Genus
)

tax$Genus[
  is.na(tax$Genus) |
    tax$Genus == ""
] <- "Unclassified"

tax_table(ps_genus)[,"Genus"] <- tax$Genus

#######################################################################
# ABUNDANCE FILTER
#######################################################################
ps_genus <- prune_taxa(
  taxa_sums(ps_genus) > 10,
  ps_genus
)

#######################################################################
# PREVALENCE FILTER
#######################################################################
prev <- apply(
  otu_table(ps_genus),
  1,
  function(x)
    sum(x > 0) / nsamples(ps_genus)
)

ps_filt <- prune_taxa(
  prev > 0.01,
  ps_genus
)

#######################################################################
# METADATA
#######################################################################
meta <- as(
  sample_data(ps_filt),
  "data.frame"
)

meta$species <- factor(
  meta$species,
  levels = c(
    "A. herba-alba",
    "A. mesatlantica",
    "A. negrei"
  )
)

meta$sample_type <- factor(
  meta$sample_type,
  levels = c(
    "Rhizosphere",
    "Root",
    "Shoot"
  )
)

meta$Group9 <- interaction(
  meta$sample_type,
  meta$species,
  sep = "_"
)

sample_data(ps_filt) <- sample_data(meta)
ps_filt <- subset_samples(
  ps_filt,
  !is.na(species)
)

ps_filt <- prune_samples(
  sample_sums(ps_filt) > 0,
  ps_filt
)
meta <- as(sample_data(ps_filt), "data.frame")

meta$Group9 <- interaction(
  meta$sample_type,
  meta$species,
  sep = "_"
)

sample_data(ps_filt) <- sample_data(meta)
#######################################################################
# SAVE REVIEWER FILES
#######################################################################
write.csv(
  meta,
  file.path(out_dir, "metadata.csv")
)

write.csv(
  as.data.frame(tax_table(ps_filt)),
  file.path(out_dir, "taxonomy.csv")
)

saveRDS(
  ps_filt,
  file.path(out_dir,
            "phyloseq_used_for_ANCOMBC2.rds")
)

#######################################################################
# RUN ANCOMBC2
#######################################################################
ancom_out <- ancombc2(
  data = ps_filt,
  tax_level = "Genus",
  fix_formula = "species + sample_type",
  p_adj_method = "fdr",
  group = "sample_type",
  global = TRUE,
  pairwise = TRUE
)

#######################################################################
# SAVE COMPLETE RESULTS
#######################################################################
saveRDS(
  ancom_out,
  file.path(out_dir,
            "ANCOMBC2_full_results.rds")
)

#######################################################################
# EXTRACT RESULTS
#######################################################################
res <- ancom_out$res

write.csv(
  res,
  file.path(out_dir,
            "ANCOMBC2_complete_table.csv")
)

#######################################################################
# SPECIES EFFECT
#######################################################################
species_cols <- grep(
  "species",
  colnames(res),
  value = TRUE
)

species_res <- res[
  ,
  c("taxon", species_cols),
  drop = FALSE
]

write.csv(
  species_res,
  file.path(out_dir,
            "species_effect.csv"),
  row.names = FALSE
)

#######################################################################
# SAMPLE TYPE EFFECT
#######################################################################
sample_cols <- grep(
  "sample_type",
  colnames(res),
  value = TRUE
)

sample_res <- res[
  ,
  c("taxon", sample_cols),
  drop = FALSE
]

write.csv(
  sample_res,
  file.path(out_dir,
            "sample_type_effect.csv"),
  row.names = FALSE
)

#######################################################################
# INTERACTION EFFECT
#######################################################################
interaction_cols <- grep(
  "species.*sample_type|sample_type.*species",
  colnames(res),
  value = TRUE
)

interaction_res <- res[
  ,
  c("taxon", interaction_cols),
  drop = FALSE
]

write.csv(
  interaction_res,
  file.path(out_dir,
            "interaction_effect.csv"),
  row.names = FALSE
)

#######################################################################
# SIGNIFICANT TAXA
#######################################################################

q_cols <- grep(
  "^q_",
  colnames(res),
  value = TRUE
)

sig_taxa <- res$taxon[
  rowSums(
    res[, q_cols, drop = FALSE] < 0.10,
    na.rm = TRUE
  ) > 0
]

#########################################################
# Remove Unknown / Unclassified taxa
#########################################################

sig_taxa <- sig_taxa[
  !grepl(
    "Unknown|Unclassified",
    sig_taxa,
    ignore.case = TRUE
  )
]

cat(
  "\nSignificant identified genera:",
  length(sig_taxa),
  "\n"
)

print(sig_taxa)

write.csv(
  data.frame(
    Significant_Genus = sig_taxa
  ),
  file.path(
    out_dir,
    "significant_genera.csv"
  ),
  row.names = FALSE
)

#######################################################################
# FIGURE 2
# ANCOMBC2 HEATMAP
#######################################################################

cat(
  "\nGenerating heatmap for ",
  length(sig_taxa),
  " significant genera\n"
)

#########################################################
# Match significant genera
#########################################################

taxdf <- as.data.frame(
  tax_table(ps_genus)
)

keep_taxa <- rownames(
  taxdf[
    taxdf$Genus %in% sig_taxa,
    ,
    drop = FALSE
  ]
)

cat(
  "Matched genera:",
  length(keep_taxa),
  "\n"
)

#########################################################
# Prune genus-level phyloseq
#########################################################

ps_sig <- prune_taxa(
  keep_taxa,
  ps_genus
)

#########################################################
# Matrix
#########################################################

mat <- as.matrix(
  otu_table(ps_sig)
)

if(!taxa_are_rows(ps_sig)){
  mat <- t(mat)
}

#########################################################
# Metadata
#########################################################

meta_heat <- as(
  sample_data(ps_sig),
  "data.frame"
)

meta_heat <- meta_heat[
  !is.na(meta_heat$species),
  ,
  drop = FALSE
]

meta_heat$Group9 <- interaction(
  meta_heat$sample_type,
  meta_heat$species,
  sep = "_"
)

mat <- mat[
  ,
  rownames(meta_heat),
  drop = FALSE
]

#########################################################
# Mean abundance per group
#########################################################

groups <- unique(
  as.character(meta_heat$Group9)
)

mat_group <- sapply(
  groups,
  function(g){
    
    idx <- rownames(meta_heat)[
      meta_heat$Group9 == g
    ]
    
    rowMeans(
      mat[, idx, drop = FALSE]
    )
    
  }
)

mat_group <- as.matrix(
  mat_group
)

#########################################################
# Replace row names with genus names
#########################################################

rownames(mat_group) <- taxdf[
  keep_taxa,
  "Genus"
]

#########################################################
# Log transform
#########################################################

mat_group <- log10(
  mat_group + 1
)

#########################################################
# Remove invariant genera
#########################################################

keep_rows <- apply(
  mat_group,
  1,
  sd,
  na.rm = TRUE
) > 0

mat_group <- mat_group[
  keep_rows,
  ,
  drop = FALSE
]

#########################################################
# Z-score
#########################################################

mat_z <- t(
  scale(
    t(mat_group)
  )
)

mat_z[
  is.na(mat_z)
] <- 0

#########################################################
# Biological order
#########################################################

desired_order <- c(
  "Rhizosphere_A. herba-alba",
  "Rhizosphere_A. mesatlantica",
  "Rhizosphere_A. negrei",
  "Root_A. herba-alba",
  "Root_A. mesatlantica",
  "Root_A. negrei",
  "Shoot_A. herba-alba",
  "Shoot_A. mesatlantica",
  "Shoot_A. negrei"
)

desired_order <- desired_order[
  desired_order %in%
    colnames(mat_z)
]

mat_z <- mat_z[
  ,
  desired_order,
  drop = FALSE
]


#######################################################################
# NATURE / ISME STYLE HEATMAP
#######################################################################

library(ComplexHeatmap)
library(circlize)

#########################################################
# Clean column names
#########################################################

colnames(mat_z) <- c(
  "Rhizo_HA",
  "Rhizo_AN",
  "Root_HA",
  "Root_AN",
  "Shoot_HA",
  "Shoot_AN"
)

#########################################################
# Ecological annotation colours
#########################################################

ha <- HeatmapAnnotation(
  
  Compartment = c(
    "Rhizosphere",
    "Rhizosphere",
    "Root",
    "Root",
    "Shoot",
    "Shoot"
  ),
  
  Species = c(
    "A. herba-alba",
    "A. negrei",
    "A. herba-alba",
    "A. negrei",
    "A. herba-alba",
    "A. negrei"
  ),
  
  col = list(
    
    Compartment = c(
      Rhizosphere = "#8C510A",
      Root        = "#1B7837",
      Shoot       = "#66BD63"
    ),
    
    Species = c(
      "A. herba-alba" = "#1F78B4",
      "A. negrei"     = "#D73027"
    )
  ),
  
  annotation_name_gp = gpar(
    fontsize = 11,
    fontface = "bold"
  )
)

#########################################################
# Strong publication palette
#########################################################

col_fun <- colorRamp2(
  c(-2, 0, 2),
  c(
    "#2166AC",
    "#FFFFFF",
    "#B2182B"
  )
)

#########################################################
# Heatmap
#########################################################

ht <- Heatmap(
  
  mat_z,
  
  name = "Z-score",
  
  col = col_fun,
  
  top_annotation = ha,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  show_column_names = FALSE,
  
  row_names_side = "right",
  
  row_names_gp = gpar(
    fontsize = 11,
    fontface = "bold"
  ),
  
  border = TRUE,
  
  rect_gp = gpar(
    col = "white",
    lwd = 1
  ),
  
  column_title = "",
  
  column_title_gp = gpar(
    fontsize = 14,
    fontface = "bold"
  ),
  
  row_title = "",
  
  row_title_gp = gpar(
    fontsize = 14,
    fontface = "bold"
  ),
  
  heatmap_legend_param = list(
    
    title = "Z-score",
    
    title_gp = gpar(
      fontsize = 12,
      fontface = "bold"
    ),
    
    labels_gp = gpar(
      fontsize = 10
    ),
    
    legend_height = unit(
      4,
      "cm"
    )
  )
)

pdf(
  file.path(
    out_dir,
    "Figure2_ANCOMBC2_Heatmap.pdf"
  ),
  width = 7,
  height = 4
)

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()

jpeg(
  file.path(
    out_dir,
    "Figure2_ANCOMBC2_Heatmap.jpeg"
  ),
  width = 3200,
  height = 2200,
  res = 500
)

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()


#########################################################
# Save matrix
#########################################################

write.csv(
  mat_group,
  file.path(
    out_dir,
    "Figure2_Heatmap_Matrix.csv"
  )
)

cat(
  "\nHeatmap successfully saved.\n"
)
#######################################################################
# SESSION INFO
#######################################################################
capture.output(
  sessionInfo(),
  file = file.path(
    out_dir,
    "sessionInfo.txt"
  )
)

cat(
  "\n========================================\n",
  "ANCOMBC2 ANALYSIS COMPLETED\n",
  "Output:", out_dir, "\n",
  "========================================\n"
)

