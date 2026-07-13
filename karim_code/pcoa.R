############################################################
## COMMUNITY STRUCTURE (PCoA + PERMANOVA)
## Artemisia ITS microbiome
##
## ASV-level Bray–Curtis
## ISME Journal / Nature Style
############################################################

rm(list = ls())

## ===============================
## LIBRARIES
## ===============================
library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)
library(fs)
library(grid)

## Optional (kept as requested)
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/MicroTest.R")
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/pairMicroTest.R")

## ===============================
## PATH & DATA
## ===============================
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"

setwd(path)

ps <- readRDS("phyloseq_ITS.rds")

betapath <- file.path(path, "result_and_plot", "PCoA")

dir_create(betapath)

cat("\n### STEP 1: Loaded phyloseq object\n")
print(ps)

## ===============================
## ISME / Nature plotting theme
## ===============================
theme_isme <- function(){
  
  theme_classic(base_family = "Arial", base_size = 14) +
    
    theme(
      
      axis.title = element_text(
        size = 17,
        face = "bold"
      ),
      
      axis.text = element_text(
        size = 14,
        face = "bold",
        colour = "black"
      ),
      
      axis.line = element_line(
        linewidth = 0.8
      ),
      
      axis.ticks = element_line(
        linewidth = 0.8
      ),
      
      legend.title = element_text(
        size = 16,
        face = "bold"
      ),
      
      legend.text = element_text(
        size = 14,
        face = "bold"
      ),
      
      legend.key = element_blank(),
      
      plot.margin = margin(
        15,
        15,
        15,
        15
      )
      
    )
  
}
## ===============================
## Publication palette
## ===============================

sample_cols <- c(
  
  Rhizosphere = "#0072B2",
  Root        = "#E69F00",
  Shoot       = "#009E73"
  
)

## ===============================
## Species shapes
## ===============================

species_shapes <- c(
  
  "A. herba-alba"   = 21,
  "A. mesatlantica" = 24,
  "A. negrei"       = 22
  
)

## ===============================
## BASIC TAXA CLEANING (UNCHANGED)
## ===============================

ps <- prune_taxa(taxa_sums(ps) > 0, ps)

cat("\n### STEP 2: After removing zero-sum taxa\n")
cat("Number of taxa:", ntaxa(ps), "\n")

## ===============================
## METADATA CLEANING (UNCHANGED)
## ===============================

sd <- as(sample_data(ps), "data.frame")

## ---- Clean sample_type ----

sd$sample_type <- sd$sample_type |>
  as.character() |>
  trimws() |>
  factor(levels = c("Bulk", "Rhizosphere", "Root", "Shoot"))

## ---- Clean species ----

sd$species <- sd$species |>
  as.character() |>
  trimws() |>
  gsub("\\s+", " ", x = _) |>
  factor()

sample_data(ps) <- sample_data(sd)

cat("\n### STEP 3: Metadata after cleaning\n")

print(table(sd$sample_type, useNA = "ifany"))

print(table(sd$species, useNA = "ifany"))

stopifnot(!any(is.na(sd$species)))

## ===============================
## REMOVE LOW-REPLICATE sample_type
## (UNCHANGED)
## ===============================

rep_counts <- sd %>%
  count(sample_type)

cat("\n### STEP 4: Replicate counts per sample_type\n")

print(rep_counts)

low_rep_types <- rep_counts %>%
  filter(n < 3) %>%
  pull(sample_type)

if(length(low_rep_types) > 0){
  
  cat(
    "\nRemoving low-replicate sample_type(s):",
    paste(low_rep_types, collapse = ", "),
    "\n"
  )
  
  keep_ids <- rownames(sd)[!(sd$sample_type %in% low_rep_types)]
  
  ps <- prune_samples(keep_ids, ps)
  
}

sd <- as(sample_data(ps), "data.frame")

cat("\n### STEP 5: After removing low-replicate groups\n")

print(table(sd$sample_type))

print(table(sd$species))

## ===============================
## REMOVE ZERO-SUM SAMPLES
## (UNCHANGED)
## ===============================

ps <- prune_samples(sample_sums(ps) > 0, ps)

sd <- as(sample_data(ps), "data.frame")

cat("\n### STEP 6: After removing zero-sum samples\n")

print(table(sd$sample_type))

print(table(sd$species))

stopifnot(length(unique(sd$species)) == 3)

## ===============================
## RELATIVE ABUNDANCE
## (UNCHANGED)
## ===============================

ps_rela <- transform_sample_counts(ps, function(x) x/sum(x))

cat("\n### STEP 7: Relative abundance OK\n")

## ===============================
## BRAY-CURTIS
## (UNCHANGED)
## ===============================

dist_bc <- phyloseq::distance(ps_rela, method = "bray")

cat("\n### STEP 8: Bray-Curtis distance computed\n")

## ===============================
## PERMANOVA
## (UNCHANGED)
## ===============================

set.seed(123)

perm_res <- adonis2(
  
  dist_bc ~ sample_type,
  
  data = as(sample_data(ps_rela), "data.frame"),
  
  permutations = 999
  
)

cat("\n### STEP 9: PERMANOVA result\n")

print(perm_res)

perm_subtitle <- paste0(
  
  "R² = ",
  
  round(perm_res$R2[1],3),
  
  ",p = ",
  
  signif(perm_res$`Pr(>F)`[1],3)
  
)

## ===============================
## PCoA
## (UNCHANGED)
## ===============================

pcoa <- cmdscale(dist_bc, k = 2, eig = TRUE)

points <- as.data.frame(pcoa$points)

colnames(points) <- c("PC1","PC2")

eig <- pcoa$eig

points$SampleID <- rownames(points)

map <- as(sample_data(ps_rela), "data.frame")

map$SampleID <- rownames(map)

points <- left_join(points, map, by = "SampleID")

cat("\n### STEP 10: Joined PCoA + metadata\n")

stopifnot(nrow(points) == nsamples(ps))

stopifnot(!any(is.na(points$sample_type)))

stopifnot(!any(is.na(points$species)))

## ===============================
## FINAL PLOT (ISME / Nature Style)
## ===============================
p_pcoa <- ggplot(
  points,
  aes(PC1, PC2)
) +
  
  ####################################################
## Confidence ellipses
####################################################

stat_ellipse(
  aes(
    fill = sample_type,
    colour = sample_type
  ),
  geom = "polygon",
  alpha = 0.10,
  linewidth = 0.8,
  level = 0.68,
  show.legend = FALSE
) +
  
  ####################################################
## Sample points
####################################################

geom_point(
  aes(
    fill  = sample_type,
    shape = species
  ),
  colour = "black",
  size   = 4.8,
  stroke = 0.9,
  alpha  = 0.95
) +
  
  ####################################################
## Colours
####################################################

scale_fill_manual(
  values = sample_cols,
  drop = FALSE
) +
  
  scale_colour_manual(
    values = sample_cols,
    guide = "none",
    drop = FALSE
  ) +
  
  ####################################################
## Shapes
####################################################

scale_shape_manual(
  values = species_shapes,
  labels = parse(text = c(
    "italic('A. herba-alba')",
    "italic('A. mesatlantica')",
    "italic('A. negrei')"
  )),
  drop = FALSE
)+
  
  ####################################################
## Labels
####################################################

labs(
  
  x = paste0(
    "PCoA 1 (",
    round(100 * eig[1] / sum(eig), 1),
    "%)"
  ),
  
  y = paste0(
    "PCoA 2 (",
    round(100 * eig[2] / sum(eig), 1),
    "%)"
  ),
  
  fill  = "Sample type",
  shape = "Species"
  
) +
  
  ####################################################
## PERMANOVA
####################################################

annotate(
  "text",
  x = min(points$PC1),
  y = max(points$PC2),
  hjust = 0,
  vjust = 1,
  label = gsub(",", "\n", perm_subtitle),
  size = 5,
  fontface = "bold"
) +
  
  ####################################################
## Legends
####################################################

guides(
  
  shape = guide_legend(
    
    order = 1,
    
    override.aes = list(
      
      size = 6,
      
      fill = "white",
      
      colour = "black",
      
      stroke = 0.9
      
    )
    
  ),
  
  fill = guide_legend(
    
    order = 2,
    
    override.aes = list(
      
      shape = 21,
      
      size = 6,
      
      colour = "black",
      
      stroke = 0.9
      
    )
    
  )
  
) +
  
  ####################################################
## Theme
####################################################

coord_equal() +
  
  theme_isme() +
  
  theme(
    
    axis.title = element_text(
      size = 17,
      face = "bold",
      colour = "black"
    ),
    
    axis.text = element_text(
      size = 14,
      face = "bold",
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    axis.ticks = element_line(
      linewidth = 0.8
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 16,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 14,
      face = "bold"
    ),
    
    legend.key.size = unit(10, "mm"),
    
    legend.spacing.y = unit(5, "mm"),
    
    panel.grid.major = element_blank(),
    
    panel.grid.minor = element_blank()
    
  )

print(p_pcoa)
## ===============================
## SAVE FIGURE
## ===============================

ggsave(
  filename = file.path(
    betapath,
    "PCoA_sample_type_species.pdf"
  ),
  plot = p_pcoa,
  device = cairo_pdf,
  width = 180,
  height = 130,
  units = "mm"
)

ggsave(
  filename = file.path(
    betapath,
    "PCoA_sample_type_species.png"
  ),
  plot = p_pcoa,
  width = 180,
  height = 130,
  units = "mm",
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = file.path(
    betapath,
    "PCoA_sample_type_species.tiff"
  ),
  p_pcoa,
  width = 180,
  height = 130,
  units = "mm",
  dpi = 600,
  compression = "lzw"
)
## ===============================
## SAVE STATISTICS FOR REVIEWERS
## ===============================

# 1. PCoA coordinates + metadata
write.csv(
  points,
  file.path(betapath, "PCoA_coordinates.csv"),
  row.names = FALSE
)

# 2. Variance explained by each PCoA axis
var_explained <- data.frame(
  Axis = paste0("PC", seq_along(eig)),
  Eigenvalue = eig,
  Percent_Variance = 100 * eig / sum(eig)
)

write.csv(
  var_explained,
  file.path(betapath, "PCoA_variance_explained.csv"),
  row.names = FALSE
)

# 3. PERMANOVA results
write.csv(
  as.data.frame(perm_res),
  file.path(betapath, "PERMANOVA_results.csv")
)

# 4. Bray-Curtis distance matrix
write.csv(
  as.matrix(dist_bc),
  file.path(betapath, "BrayCurtis_distance_matrix.csv")
)
cat("\n### DONE: All checks passed. ###\n")
