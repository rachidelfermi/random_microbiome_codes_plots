#!/usr/bin/env Rscript
############################################################
## CORE MICROBIOME — MERGED GENUS
## Artemisia ITS microbiome
##
## Structure
##   Sample_type core
############################################################

suppressPackageStartupMessages({
  
  library(fs)
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(ggtext)
})

############################################################
## PARAMETERS
############################################################

TAX_LEVEL  <- "Genus"

DETECTION  <- 0.001

PREVALENCE <- 0.50

TOP_N <- 30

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

core_base_dir <- file.path(
  path,
  "result_and_plot",
  "Core_microbiome_sample_type"
)

dir_create(core_base_dir)

############################################################
## COLOUR PALETTE
############################################################

base_cols <- c(
  
  "#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E",
  "#E6AB02","#A6761D","#666666","#1F78B4","#B2DF8A",
  "#FB9A99","#CAB2D6","#FDBF6F","#33A02C","#E31A1C",
  "#6A3D9A","#FF7F00","#A6CEE3","#B15928","#17BECF",
  "#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3",
  "#FDB462","#B3DE69","#FCCDE5","#BC80BD","#CCEBC5"
  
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
  ] <- "Unknown"
  
  gen_vec <- make.unique(gen_vec)
  
  taxa_names(ps_obj) <- gen_vec
  
  ps_obj
  
}
############################################################
## CORE GENERIC FUNCTION
############################################################

run_core_generic <- function(ps_obj,
                             group_col,
                             save_dir,
                             title_label){
  
  dir_create(save_dir)
  
  ##########################################################
  ## Prepare phyloseq
  ##########################################################
  
  ps_tax <- force_genus_taxa(ps_obj)
  
  ps_comp <- microbiome::transform(
    ps_tax,
    "compositional"
  )
  
  ##########################################################
  ## REMOVE UNKNOWN / UNCLASSIFIED GENERA
  ##########################################################
  
  remove_taxa <- grepl(
    "^(Unknown|Unclassified)",
    taxa_names(ps_comp)
  )
  
  ps_comp <- prune_taxa(
    !remove_taxa,
    ps_comp
  )
  
  ##########################################################
  ## Metadata
  ##########################################################
  
  md <- as(
    sample_data(ps_comp),
    "data.frame"
  )
  
  groups <- factor(md[[group_col]])
  
  ##########################################################
  ## Core abundance
  ##########################################################
  
  group_means <- list()
  
  for(lev in levels(groups)){
    
    keep_ids <- rownames(md)[groups == lev]
    
    if(length(keep_ids) == 0)
      next
    
    ps_g <- prune_samples(
      keep_ids,
      ps_comp
    )
    
    ########################################################
    ## Core taxa
    ########################################################
    
    core_taxa <- microbiome::core_members(
      
      ps_g,
      
      detection = DETECTION,
      
      prevalence = PREVALENCE
      
    )
    
    if(length(core_taxa) == 0)
      next
    
    ########################################################
    ## OTU table
    ########################################################
    
    mat <- as(
      otu_table(ps_g),
      "matrix"
    )
    
    if(!taxa_are_rows(ps_g))
      mat <- t(mat)
    
    mat <- mat[
      rownames(mat) %in% core_taxa,
      ,
      drop = FALSE
    ]
    
    ########################################################
    ## Relative abundance
    ########################################################
    
    rel <- sweep(
      mat,
      2,
      colSums(mat),
      "/"
    )
    
    mean_rel <- rowMeans(
      rel,
      na.rm = TRUE
    )
    
    mean_rel <- mean_rel / sum(mean_rel)
    
    group_means[[lev]] <- mean_rel
    
  }
  
  ##########################################################
  ## Nothing detected
  ##########################################################
  
  if(length(group_means) == 0){
    
    message("No core taxa detected.")
    
    return(NULL)
    
  }
  
  ##########################################################
  ## Long table
  ##########################################################
  
  core_long <- bind_rows(
    
    lapply(
      
      names(group_means),
      
      function(l){
        
        tibble(
          
          Group = l,
          
          Taxon = names(group_means[[l]]),
          
          MeanRelativeAbundance =
            as.numeric(group_means[[l]])
          
        )
        
      }
      
    )
    
  )
  
  ##########################################################
  ## Top taxa
  ##########################################################
  
  tax_order <- core_long %>%
    
    group_by(Taxon) %>%
    
    summarise(
      
      total = sum(MeanRelativeAbundance),
      
      .groups = "drop"
      
    ) %>%
    
    arrange(desc(total)) %>%
    
    slice_head(n = TOP_N) %>%
    
    pull(Taxon)
  
  ##########################################################
  ## Others
  ##########################################################
  
  core_long <- core_long %>%
    
    mutate(
      
      Taxon = ifelse(
        
        Taxon %in% tax_order,
        
        Taxon,
        
        "Others"
        
      )
      
    ) %>%
    
    group_by(
      Group,
      Taxon
    ) %>%
    
    summarise(
      
      MeanRelativeAbundance =
        sum(MeanRelativeAbundance),
      
      .groups = "drop"
      
    )
  
  ##########################################################
  ## Order taxa
  ##########################################################
  
  core_long$Taxon <- factor(
    
    core_long$Taxon,
    
    levels = c(
      tax_order,
      "Others"
    )
    
  )
  
  ##########################################################
  ## Palette
  ##########################################################
  
  pal <- setNames(
    
    base_cols[
      seq_len(length(tax_order))
    ],
    
    tax_order
    
  )
  
  pal["Others"] <- "#D9D9D9"
  
  ##########################################################
  ## Save table
  ##########################################################
  
  write.csv(
    
    core_long,
    
    file.path(
      save_dir,
      "core_long.csv"
    ),
    
    row.names = FALSE
    
  )
  
  ##########################################################
  ## Return
  ##########################################################
  
  return(
    
    list(
      
      core_long = core_long,
      
      palette = pal,
      
      title = title_label
      
    )
    
  )
  
}
############################################################
## RUN CORE MICROBIOME
############################################################

message("========================================")
message(" Core microbiome by sample type")
message("========================================")

res <- run_core_generic(
  
  ps_obj      = ps_all,
  
  group_col   = "sample_type",
  
  save_dir    = core_base_dir,
  
  title_label = "Core microbiome by sample type"
  
)

if(is.null(res))
  stop("No core taxa detected.")

core_long <- res$core_long
pal       <- res$palette

############################################################
## PLOT
############################################################

## Italic legend labels
tax_labels <- levels(core_long$Taxon)

tax_labels <- ifelse(
  tax_labels == "Others",
  "Others",
  paste0("<i>", tax_labels, "</i>")
)

p <- ggplot(
  core_long,
  aes(
    x = Group,
    y = MeanRelativeAbundance,
    fill = Taxon
  )
) +
  
  geom_bar(
    stat = "identity",
    width = 0.75
  ) +
  
  scale_fill_manual(
    values = pal,
    breaks = levels(core_long$Taxon),
    labels = tax_labels,
    name = "Genus"
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0,1),
    expand = c(0,0)
  ) +
  
  labs(
    x = "Sample type",
    y = "Relative abundance (core)"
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
      margin = margin(t = 12)
    ),
    
    axis.title.y = element_text(
      size = 17,
      face = "bold",
      colour = "black",
      margin = margin(r = 12)
    ),
    
    ####################################################
    ## Axis text
    ####################################################
    
    axis.text.x = element_text(
      size = 14,
      face = "bold",
      colour = "black",
      angle = 0
    ),
    
    axis.text.y = element_text(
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
      size = 11,
      colour = "black"
    ),
    
    legend.key.height = unit(4, "mm"),
    
    legend.key.width = unit(4, "mm"),
    
    legend.spacing.y = unit(1.2, "mm"),
    
    ####################################################
    ## Panel
    ####################################################
    
    panel.grid.major.x = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    panel.border = element_blank(),
    
    axis.line.x = element_line(
      linewidth = 0.8,
      colour = "black"
    ),
    
    axis.line.y = element_line(
      linewidth = 0.8,
      colour = "black"
    ),
    
    plot.margin = margin(
      15,
      15,
      15,
      15
    )
    
  )

print(p)
############################################################
## SAVE FIGURES
############################################################

ggsave(
  filename = file.path(
    core_base_dir,
    "Core_microbiome_sample_type.pdf"
  ),
  plot = p,
  device = cairo_pdf,
  width = 240,
  height = 130,
  units = "mm"
)

ggsave(
  filename = file.path(
    core_base_dir,
    "Core_microbiome_sample_type.png"
  ),
  plot = p,
  width = 240,
  height = 130,
  units = "mm",
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = file.path(
    core_base_dir,
    "Core_microbiome_sample_type.tiff"
  ),
  plot = p,
  width = 240,
  height = 130,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

############################################################
## SAVE OBJECT
############################################################

saveRDS(
  p,
  file.path(
    core_base_dir,
    "Core_microbiome_sample_type.rds"
  )
)

message("")
message("Core microbiome analysis completed.")