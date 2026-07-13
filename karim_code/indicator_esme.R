#!/usr/bin/env Rscript
############################################################
## INDICATOR SPECIES — ARTEMISIA ITS
############################################################

suppressPackageStartupMessages({
  
  library(phyloseq)
  library(indicspecies)
  library(tidyverse)
  library(ggplot2)
  library(fs)
  library(ggtext)
})

############################################################
## PARAMETERS
############################################################

TAX_LEVEL <- "Genus"

TOP_N <- 15

P_CUTOFF <- 0.50      ## exploratory

############################################################
## PATH
############################################################

path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"

setwd(path)

############################################################
## INPUT
############################################################

ps_file <- "phyloseq_ITS.rds"

############################################################
## OUTPUT
############################################################

out_base <- file.path(
  path,
  "result_and_plot",
  "indicator_output_species"
)

dir_create(out_base)

############################################################
## COLORS
############################################################

base_cols <- c(
  
  "#E7298A",
  "#E6AB02",
  "#1F78B4",
  "#B2DF8A",
  "#FB9A99",
  "#FDBF6F",
  "#33A02C",
  "#E31A1C"
  
)

############################################################
## LOAD PHYLOSEQ
############################################################

message("Reading phyloseq...")

ps_all <- readRDS(ps_file)

############################################################
## REMOVE EMPTY SAMPLES
############################################################

ps_all <- prune_samples(
  
  sample_sums(ps_all) > 0,
  
  ps_all
  
)

############################################################
## REMOVE EMPTY TAXA
############################################################

ps_all <- prune_taxa(
  
  taxa_sums(ps_all) > 0,
  
  ps_all
  
)

############################################################
## REMOVE BULK (<3 replicates)
############################################################

meta <- data.frame(
  sample_data(ps_all),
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
  
  ps_all <- prune_samples(
    keep,
    ps_all
  )
  
}

############################################################
## REMOVE EMPTY TAXA AGAIN
############################################################

ps_all <- prune_taxa(
  
  taxa_sums(ps_all) > 0,
  
  ps_all
  
)

############################################################
## FORCE GENUS TAXA
############################################################

force_genus_taxa <- function(ps_obj){
  
  ps_obj <- tax_glom(
    ps_obj,
    taxrank = TAX_LEVEL,
    NArm = FALSE
  )
  
  gen_vec <- as.character(
    tax_table(ps_obj)[, TAX_LEVEL]
  )
  
  gen_vec[
    is.na(gen_vec) |
      gen_vec == ""
  ] <- "Unclassified"
  
  gen_vec <- make.unique(gen_vec)
  
  taxa_names(ps_obj) <- gen_vec
  
  return(ps_obj)
  
}

############################################################
## GENERIC INDICATOR RUNNER
############################################################

run_indicator_generic <- function(ps_obj,
                                  group_col,
                                  save_dir,
                                  title_label){
  
  dir_create(save_dir)
  
  ##########################################################
  ## Prepare phyloseq
  ##########################################################
  
  ps_tax <- force_genus_taxa(ps_obj)
  
  ##########################################################
  ## Remove Unknown / Unclassified
  ##########################################################
  
  ps_tax <- prune_taxa(
    !grepl("^(Unknown|Unclassified)", taxa_names(ps_tax)),
    ps_tax
  )
  
  ##########################################################
  ## Metadata
  ##########################################################
  
  meta <- as(sample_data(ps_tax), "data.frame")
  
  groups <- factor(meta[[group_col]])
  
  if(length(unique(groups)) < 2){
    
    message("Only one group detected.")
    
    return(NULL)
    
  }
  
  ##########################################################
  ## OTU table
  ##########################################################
  
  asv_tab <- t(otu_table(ps_tax))
  
  ##########################################################
  ## Indicator analysis
  ##########################################################
  
  set.seed(123)
  
  ind <- multipatt(
    
    asv_tab,
    
    groups,
    
    func = "IndVal.g",
    
    duleg = TRUE,
    
    control = how(nperm = 999)
    
  )
  
  ##########################################################
  ## Results
  ##########################################################
  
  ind_df <- as.data.frame(ind$sign)
  
  ind_df$Genus <- rownames(ind_df)
  
  write.csv(
    
    ind_df,
    
    file.path(
      save_dir,
      paste0("indicator_FULL_", group_col, ".csv")
    ),
    
    row.names = FALSE
    
  )
  
  ##########################################################
  ## Adjusted P values
  ##########################################################
  
  ind_df <- ind_df %>%
    
    mutate(
      
      padj = p.adjust(
        p.value,
        method = "BH"
      )
      
    ) %>%
    
    filter(
      
      padj <= P_CUTOFF
      
    )
  
  if(nrow(ind_df) == 0){
    
    message("No significant indicators.")
    
    return(NULL)
    
  }
  
  ##########################################################
  ## Plot table
  ##########################################################
  
  ind_df <- ind_df %>%
    
    mutate(
      
      Group = levels(groups)[index],
      
      logP = -log10(padj)
      
    ) %>%
    
    arrange(
      
      desc(stat)
      
    ) %>%
    
    slice_head(
      
      n = TOP_N
      
    )
  
  write.csv(
    
    ind_df,
    
    file.path(
      
      save_dir,
      
      paste0("indicator_", group_col, ".csv")
      
    ),
    
    row.names = FALSE
    
  )
  ##########################################################
  ## Shorten long taxon names for plotting
  ##########################################################
  
  ind_df$Genus <- gsub(
    "^Dothidotthiaceae_gen_Incertae_sedis$",
    "Dothidotthiaceae gen",
    ind_df$Genus
  )
  ##########################################################
  ## Factor order
  ##########################################################
  
  ind_df$Genus <- factor(
    
    ind_df$Genus,
    
    levels = rev(unique(ind_df$Genus))
    
  )
  
  ##########################################################
  ## Palette
  ##########################################################
  
  groups_unique <- unique(ind_df$Group)
  
  pal <- setNames(
    
    base_cols[
      seq_len(length(groups_unique))
    ],
    
    groups_unique
    
  )
  
  ##########################################################
  ## Plot
  ##########################################################
  ############################################################
  ## Species labels (italic)
  ############################################################
  
  species_labels <- levels(groups)
  
  species_labels <- paste0(
    "<i>",
    species_labels,
    "</i>"
  )
  
  ############################################################
  ## Genus labels (italic)
  ############################################################
  
  ind_df$Genus_label <- paste0(
    "<i>",
    ind_df$Genus,
    "</i>"
  )
  
  ############################################################
  ## PLOT
  ############################################################
  
  p <- ggplot(
    
    ind_df,
    
    aes(
      
      x = stat,
      
      y = Genus_label,
      
      colour = Group,
      
      size = logP
      
    )
    
  ) +
    
    geom_point(
      alpha = 0.9
    ) +
    
    scale_color_manual(
      
      values = pal,
      
      breaks = levels(groups),
      
      labels = species_labels,
      
      name = "Species"
      
    ) +
    
    scale_y_discrete(
      labels = function(x) x
    ) +
    
    scale_size_continuous(
      
      range = c(3,8),
      
      name = expression(-log[10](adjusted~italic(P)))
      
    ) +
    
    labs(
      
      x = "Indicator value",
      
      y = "Genus"
      
    ) +
    
    theme_bw(
      
      base_family = "Arial",
      
      base_size = 14
      
    ) +
    
    theme(
      
      ####################################################
      ## Axis titles
      ####################################################
      
      axis.title.x = element_text(
        size = 17,
        face = "bold",
        colour = "black",
        margin = margin(t = 10)
      ),
      
      axis.title.y = element_text(
        size = 17,
        face = "bold",
        colour = "black",
        margin = margin(r = 10)
      ),
      
      ####################################################
      ## Axis text
      ####################################################
      
      axis.text.x = element_text(
        size = 14,
        face = "bold",
        colour = "black"
      ),
      
      axis.text.y = ggtext::element_markdown(
        size = 14,
        face = "bold",
        colour = "black"
      ),
      
      axis.line = element_line(
        linewidth = 0.8,
        colour = "black"
      ),
      
      axis.ticks = element_line(
        linewidth = 0.8,
        colour = "black"
      ),
      
      ####################################################
      ## Legend
      ####################################################
      
      legend.position = "right",
      
      legend.title = element_text(
        size = 15,
        face = "bold",
        colour = "black"
      ),
      
      legend.text = ggtext::element_markdown(
        size = 13,
        colour = "black"
      ),
      
      legend.key.height = unit(4,"mm"),
      
      legend.key.width = unit(4,"mm"),
      
      legend.spacing.y = unit(1.2,"mm"),
      
      ####################################################
      ## Panel
      ####################################################
      
      panel.grid.major.x = element_blank(),
      
      panel.grid.minor = element_blank(),
      
      panel.border = element_blank(),
      
      axis.line.x = element_line(
        linewidth = 0.8
      ),
      
      axis.line.y = element_line(
        linewidth = 0.8
      )
      
    )
  
  print(p)
  ##########################################################
  ## SAVE
  ##########################################################
  
  ggsave(
    file.path(
      save_dir,
      paste0("indicator_", group_col, ".pdf")
    ),
    p,
    device = cairo_pdf,
    width = 180,
    height = 140,
    units = "mm"
  )
  
  ggsave(
    file.path(
      save_dir,
      paste0("indicator_", group_col, ".png")
    ),
    p,
    width = 180,
    height = 140,
    units = "mm",
    dpi = 600,
    bg = "white"
  )
  
  ggsave(
    file.path(
      save_dir,
      paste0("indicator_", group_col, ".tiff")
    ),
    p,
    width = 180,
    height = 140,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  saveRDS(
    
    p,
    
    file.path(
      
      save_dir,
      
      paste0("indicator_", group_col, ".rds")
      
    )
    
  )
  
  return(p)
  
}
############################################################
## INDICATOR ANALYSIS
## Plant species
############################################################

message("========================================")
message(" Indicator genera by plant species")
message("========================================")

p_species <- run_indicator_generic(
  
  ps_obj = ps_all,
  
  group_col = "species",
  
  save_dir = out_base,
  
  title_label = "Indicator genera by Artemisia species"
  
)

if(is.null(p_species)){
  
  message("No significant indicator genera detected.")
  
}else{
  
  message("")
  
  message("Indicator species analysis completed.")
  
}
