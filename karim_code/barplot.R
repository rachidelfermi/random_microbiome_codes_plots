############################################################
## Relative abundance barplot (mammal logic + replicate filter)
## Artemisia ITS microbiome
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

## ===============================
## LIBRARIES
## ===============================

library(phyloseq)
library(tidyverse)
library(ggplot2)
library(scales)
library(microbiome)

## ===============================
## PALETTE (RANK-BASED)
## ===============================

mypal1 <- c(
  "1" = "#024CAA","2" = "#F95454","3" = "#347928","4" = "#984EA3","5" = "#FF7F00",
  "6" = "#FFFF33","7" = "#A65628","8" = "#F781BF","9" = "#5C9599",
  "10" = "#66C2A5","11" = "#8DA0CB","12" = "#E78AC3","13" = "#A6D854",
  "14" = "#6A3D9A","15" = "#E5C494","16" = "#1F78B4","17" = "#FC8D62",
  "18" = "#66C2A5","19" = "#E41A1C","Others" = "#CCCCCC"
)

TOP_N    <- 19
TAX_RANK <- "Genus"   # change to "Order" or "Phylum" if needed

## ===============================
## PATH & LOAD DATA
## ===============================

path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"

setwd(path)

ps <- readRDS("phyloseq_ITS.rds")

barplot <- file.path(path, "result_and_plot", "barplot")

dir_create(barplot)
## ===============================
## PRUNE EMPTY SAMPLES
## ===============================

ps <- prune_samples(sample_sums(ps) > 0, ps)

## ===============================
## REMOVE LOW-REPLICATE GROUPS (< 3)
## ===============================

meta_df <- data.frame(sample_data(ps), check.names = FALSE)

cat("\n=== Replicate counts BEFORE filtering ===\n")
print(table(meta_df$species, meta_df$sample_type))

low_rep_groups <- meta_df %>%
  count(species, sample_type) %>%
  filter(n < 3)

if (nrow(low_rep_groups) > 0) {
  cat("\n⚠ Removing groups with < 3 replicates:\n")
  print(low_rep_groups)
  
  samples_to_remove <- meta_df %>%
    semi_join(low_rep_groups, by = c("species", "sample_type")) %>%
    rownames()
  
  cat("\n🗑 Samples removed:\n")
  print(samples_to_remove)
  
  ps <- prune_samples(
    !(sample_names(ps) %in% samples_to_remove),
    ps
  )
} else {
  cat("\n✅ No low-replicate groups detected\n")
}

meta_df <- data.frame(sample_data(ps), check.names = FALSE)

cat("\n=== Replicate counts AFTER filtering ===\n")
print(table(meta_df$species, meta_df$sample_type))

## ===============================
## 🔴 RENAME NA TAXONOMY → "Unknown"
## (BEFORE tax_glom)
## ===============================

tax <- as(tax_table(ps), "matrix")
tax[, TAX_RANK][is.na(tax[, TAX_RANK]) | tax[, TAX_RANK] == ""] <- "Unknown"
tax_table(ps) <- tax_table(tax)

## ===============================
## TRANSFORM TO COMPOSITIONAL
## ===============================

ps <- microbiome::transform(ps, "compositional")

## ===============================
## AGGLOMERATE AT TAX_RANK
## ===============================

ps_tax <- tax_glom(ps, taxrank = TAX_RANK)
ps_tax <- prune_samples(sample_sums(ps_tax) > 0, ps_tax)

## ===============================
## MELT
## ===============================

graph <- psmelt(ps_tax)
graph[[TAX_RANK]] <- as.character(graph[[TAX_RANK]])

## ===============================
## GLOBAL TAXON ABUNDANCE (MAMMAL LOGIC)
## ===============================

taxa_abundance <- sort(
  tapply(graph$Abundance, graph[[TAX_RANK]], sum),
  decreasing = TRUE
)

top_taxa <- names(taxa_abundance)[1:min(TOP_N, length(taxa_abundance))]

## ===============================
## BUILD NAMED PALETTE (TAXON → COLOR)
## ===============================

dynamic_palette <- setNames(
  mypal1[as.character(seq_along(top_taxa))],
  top_taxa
)

dynamic_palette["Others"] <- mypal1["Others"]

cat("\n=== Taxon ranking (global) ===\n")
print(data.frame(
  Rank = seq_along(top_taxa),
  Taxon = top_taxa,
  Color = mypal1[as.character(seq_along(top_taxa))]
))

## ===============================
## COLLAPSE NON-TOP TAXA → "Others"
## ===============================

graph[[TAX_RANK]][!(graph[[TAX_RANK]] %in% top_taxa)] <- "Others"
graph[[TAX_RANK]] <- factor(
  graph[[TAX_RANK]],
  levels = c(top_taxa, "Others")
)

## ===============================
## NORMALIZE AGAIN PER species × sample_type
## ===============================

graph <- graph %>%
  group_by(species, sample_type) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

p <- ggplot(
  graph,
  aes(
    x = species,
    y = Abundance,
    fill = .data[[TAX_RANK]]
  )
) +
  
  ####################################################
## Bars (UNCHANGED)
####################################################

geom_bar(
  stat = "identity",
  position = "stack",
  width = 0.75
) +
  
  ####################################################
## Facets (UNCHANGED)
####################################################

facet_wrap(
  ~sample_type,
  nrow = 1,
  scales = "free_x"
) +

scale_x_discrete(
    labels = parse(text = c(
      "italic('A. herba-alba')",
      "italic('A. mesatlantica')",
      "italic('A. negrei')"
    ))
  ) +
  ####################################################
## Y axis (UNCHANGED)
####################################################

scale_y_continuous(
  labels = percent_format(),
  expand = c(0,0)
) +
  
  ####################################################
## Colours (UNCHANGED)
####################################################

scale_fill_manual(
  values = dynamic_palette,
  name = TAX_RANK,
  labels = function(x) {
    sapply(
      x,
      function(y) {
        if (y == "Others") {
          "Others"
        } else if (y == "Unknown") {
          "Unknown"
        } else {
          bquote(italic(.(y)))
        }
      },
      simplify = FALSE
    )
  }
)+
  
  ####################################################
## Labels
####################################################

labs(
  
  x = "Species",
  
  y = "Relative abundance"
  
) +
  
  ####################################################
## ISME Theme
####################################################

theme_bw(
  base_family = "Arial",
  base_size = 14
) +
  
  theme(
    
    ####################################################
    ## Axis
    ####################################################
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 14,
      face = "bold",
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 14,
      face = "bold",
      colour = "black"
    ),
    
    axis.title.x = element_text(
      size = 18,
      face = "bold",
      margin = margin(t = 12)
    ),
    
    axis.title.y = element_text(
      size = 18,
      face = "bold",
      margin = margin(r = 12)
    ),
    
    ####################################################
    ## Facets
    ####################################################
    
    strip.text = element_text(
      size = 17,
      face = "bold",
      colour = "black"
    ),
    
    strip.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    ####################################################
    ## Legend
    ####################################################
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 15,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 11
    ),
    
    legend.key.size = unit(4.5, "mm"),
    
    legend.spacing.y = unit(1.5, "mm"),
    
    ####################################################
    ## Grid
    ####################################################
    
    panel.grid.major.x = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.4
    ),
    
    ####################################################
    ## Panel
    ####################################################
    
    panel.border = element_blank(),
    
    axis.line = element_line(
      linewidth = 0.8,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.8
    ),
    
    panel.spacing = unit(5, "mm"),
    
    plot.margin = margin(
      15,
      15,
      15,
      15
    )
    
  )

print(p)

## ===============================
## SAVE
## ===============================


## PDF (publication vector format)
ggsave(
  filename = file.path(
    barplot,
    paste0(TAX_RANK, "_logic_with_replicate_filter.pdf")
  ),
  plot = p,
  device = cairo_pdf,
  width = 240,
  height = 130,
  units = "mm"
)

## PNG (presentations / review)
ggsave(
  filename = file.path(
    barplot,
    paste0(TAX_RANK, "_logic_with_replicate_filter.png")
  ),
  plot = p,
  width = 240,
  height = 130,
  units = "mm",
  dpi = 600,
  bg = "white"
)

## TIFF (journal submission)
ggsave(
  filename = file.path(
    barplot,
    paste0(TAX_RANK, "_logic_with_replicate_filter.tiff")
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
## END
############################################################
