#!/usr/bin/env Rscript

############################################################
## FIGURE 5 STYLE PCA
## SOIL PHYSICOCHEMICAL VARIABLES
## GRARA ONLY
## Replicates Heliyon Fig. 5 Style
############################################################

rm(list = ls())

############################################################
# LIBRARIES
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(fs)
  library(ggrepel)
  library(grid)
})

############################################################
# PATHS
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps_file  <- "phyloseq_genus_res_merged_SiteRenamed.rds"
env_file <- "Soil_Physico_Chemical.csv"

out_path <- file.path(
  base_path,
  "result_and_plot",
  "Environmental_PCA_Grara"
)

dir_create(out_path)

############################################################
# LOAD PHYLOSEQ
############################################################

ps <- readRDS(ps_file)

############################################################
# FILTER GRARA
############################################################

ps <- subset_samples(
  ps,
  Ecosystem == "Grara"
)

ps <- prune_samples(
  sample_sums(ps) > 0,
  ps
)

############################################################
# LOAD SOIL DATA
############################################################

env_data <- read.csv(
  env_file,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

env_data <- env_data %>%
  filter(
    Ecosystem == "Grara"
  )

env_data[env_data == "< LQ"] <- NA

env_data <- env_data %>%
  mutate(
    across(
      -c(ID, Ecosystem, Site),
      ~ as.numeric(
        gsub(",", ".", .)
      )
    )
  )

rownames(env_data) <- trimws(
  env_data$ID
)

############################################################
# MATCH ENVIRONMENTAL DATA
# SAME LOGIC AS HEATMAP SCRIPT
############################################################

meta_df <- as(
  sample_data(ps),
  "data.frame"
)

meta_df$Sample <- rownames(meta_df)

meta_df$Exp_ID <- trimws(
  meta_df$Exp_ID
)

common_ids <- intersect(
  meta_df$Exp_ID,
  rownames(env_data)
)

meta_df <- meta_df %>%
  filter(
    Exp_ID %in% common_ids
  )

ps <- prune_samples(
  meta_df$Sample,
  ps
)

soil_df <- env_data[
  meta_df$Exp_ID,
]

############################################################
# KEEP NUMERIC VARIABLES
############################################################

soil_numeric <- soil_df %>%
  select(
    where(is.numeric)
  )

############################################################
# REMOVE EMPTY COLUMNS
############################################################

soil_numeric <- soil_numeric[
  ,
  colSums(
    is.na(soil_numeric)
  ) < nrow(soil_numeric)
]

############################################################
# IMPUTE MISSING VALUES
############################################################

for(i in seq_len(
  ncol(soil_numeric)
)){
  
  soil_numeric[
    is.na(soil_numeric[, i]),
    i
  ] <- median(
    soil_numeric[, i],
    na.rm = TRUE
  )
  
}

############################################################
# CLEAN VARIABLE NAMES
############################################################

colnames(soil_numeric) <- colnames(
  soil_numeric
) %>%
  gsub(
    " \\(.*?\\)",
    "",
    .
  ) %>%
  gsub(
    "%",
    "",
    .
  ) %>%
  gsub(
    "[/ -]",
    "_",
    .
  )

############################################################
# PCA
############################################################

pca <- prcomp(
  soil_numeric,
  center = TRUE,
  scale. = TRUE
)

############################################################
# VARIANCE EXPLAINED
############################################################

var_exp <- round(
  100 *
    summary(pca)$importance[
      2,
    ],
  1
)

############################################################
# SAMPLE SCORES
############################################################

scores <- as.data.frame(
  pca$x
)

scores$Sample <- meta_df$Sample
scores$Exp_ID <- meta_df$Exp_ID

scores$Site <- factor(
  meta_df$Site
)

scores$Plant_type <- factor(
  meta_df$Plant_type
)

scores$Sample_type <- factor(
  meta_df$Sample_type
)

############################################################
# CHECK SITE COUNTS
############################################################

print(
  table(scores$Site)
)

############################################################
# PCA LOADINGS
############################################################

loadings <- as.data.frame(
  pca$rotation
)

loadings$Variable <- rownames(
  loadings
)

############################################################
# SCALE ARROWS
############################################################

arrow_mult <- min(
  
  (
    max(scores$PC1) -
      min(scores$PC1)
  ) /
    (
      max(loadings$PC1) -
        min(loadings$PC1)
    ),
  
  (
    max(scores$PC2) -
      min(scores$PC2)
  ) /
    (
      max(loadings$PC2) -
        min(loadings$PC2)
    )
  
) * 0.75

loadings$PC1 <- loadings$PC1 *
  arrow_mult

loadings$PC2 <- loadings$PC2 *
  arrow_mult

############################################################
# SAVE TABLES
############################################################

write.csv(
  scores,
  file.path(
    out_path,
    "PCA_SampleScores.csv"
  ),
  row.names = FALSE
)

write.csv(
  loadings,
  file.path(
    out_path,
    "PCA_Loadings.csv"
  ),
  row.names = FALSE
)

############################################################
# COLORS
############################################################

site_cols <- c(
  Site1 = "#4DAF4A",
  Site2 = "#377EB8"
)

############################################################
# PCA BIPLOT
############################################################

p <- ggplot() +
  
  geom_hline(
    yintercept = 0,
    linewidth = 0.4,
    colour = "grey70"
  ) +
  
  geom_vline(
    xintercept = 0,
    linewidth = 0.4,
    colour = "grey70"
  ) +
  
  stat_ellipse(
    data = scores,
    aes(
      PC1,
      PC2,
      colour = Site
    ),
    linewidth = 0.8,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  
  geom_segment(
    data = loadings,
    aes(
      x = 0,
      y = 0,
      xend = PC1,
      yend = PC2
    ),
    arrow = arrow(
      length = unit(
        0.25,
        "cm"
      )
    ),
    linewidth = 0.6,
    colour = "black"
  ) +
  
  geom_text_repel(
    data = loadings,
    aes(
      PC1,
      PC2,
      label = Variable
    ),
    size = 3.8,
    fontface = "bold",
    colour = "black",
    box.padding = 0.4,
    point.padding = 0.3,
    max.overlaps = Inf
  ) +
  
  geom_point(
    data = scores,
    aes(
      PC1,
      PC2,
      fill = Site
    ),
    shape = 21,
    colour = "black",
    size = 4.5,
    stroke = 0.7,
    alpha = 0.95
  ) +
  
  scale_fill_manual(
    values = site_cols
  ) +
  
  scale_colour_manual(
    values = site_cols
  ) +
  
  labs(
    title = "  ",
    x = paste0(
      "PC1 (",
      var_exp[1],
      "%)"
    ),
    y = paste0(
      "PC2 (",
      var_exp[2],
      "%)"
    )
  ) +
  
  coord_equal() +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(
      face = "bold",
      size = 14
    ),
    legend.title = element_blank(),
    legend.position = "right"
  )

############################################################
# DISPLAY
############################################################

print(p)

############################################################
# SAVE PNG
############################################################

ggsave(
  file.path(
    out_path,
    "Grara_Soil_PCA_Fig5Style.png"
  ),
  p,
  width = 7,
  height = 5,
  dpi = 600
)

############################################################
# SAVE PDF
############################################################

ggsave(
  file.path(
    out_path,
    "Grara_Soil_PCA_Fig5Style.pdf"
  ),
  p,
  width = 6,
  height = 5
)

############################################################
# DONE
############################################################

message(
  "PCA figure saved in: ",
  out_path
)
