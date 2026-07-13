library(readr)
library(ggpicrust2)
library(tibble)
library(tidyverse)
library(ggprism)
library(patchwork)
library(GGally)
library(dplyr)
path<-"/home/bio/Genomics/dada2_github/malika/malika_16s/16s_vaginal_microbiota_malika"
setwd(path)
ps = base::readRDS("/home/bio/Genomics/dada2_github/malika/malika_16s/16s_vaginal_microbiota_malika/results/physeq_obj_800_rarefy.rds")
ps = ps %>% subset_samples.wt("CC after treatment","Precancer",TRUE) 
metadata <- sample_data(ps)
table(metadata$Category)

metadata$SampleID <- rownames(metadata)
metadata <- metadata[metadata$Category %in% c("CC after treatment", "Control"), ]
table(metadata$Category)

kegg_abundance <-
  ko2kegg_abundance(
    "/home/bio/Genomics/dada2_github/malika/malika_16s/16s_vaginal_microbiota_malika/results/picrust_results/pred_metagenome_unstrat.tsv"
  )


head(kegg_abundance)
kegg_abundance2 <- kegg_abundance[, metadata$SampleID]

head(kegg_abundance2)

metadata$Category <- factor(metadata$Category, levels = c("CC after treatment", "Control"))

# Aldex2
ko_AlDEx <-
  pathway_daa(
    abundance = kegg_abundance2,
    metadata = metadata,
    group = "Category", 
    daa_method = "ALDEx2",
    select = NULL,
    reference = NULL
  )


ko_AlDEx %>% head()
ko_AlDEx$p_adjust
ko_AlDEx %>% tail() 

ko_AlDEx_df <-   ko_AlDEx[ko_AlDEx$method == "ALDEx2_Wilcoxon rank test", ]

ko_annotation <-pathway_annotation(pathway = "KO",
                                   daa_results_df = ko_AlDEx_df, 
                                   ko_to_kegg = TRUE)

