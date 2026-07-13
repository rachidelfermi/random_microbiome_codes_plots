############################################################
## dbRDA — Artemisia ITS microbiome ~ soil variables
## Colored by Artemisia species
############################################################

rm(list = ls())

## ===============================
## LIBRARIES
## ===============================

library(phyloseq)
library(vegan)
library(tidyverse)
library(glue)
library(ggrepel)
library(fs)
library(ggnewscale)

## ===============================
## PATHS & DATA
## ===============================

path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisia microbiome analysis_ITS"
setwd(path)

ps <- readRDS("phyloseq_ITS.rds")

## ===============================
## OUTPUT FOLDER
## ===============================

res_path <- file.path(
  path,
  "result_and_plot",
  "dbRDA_ITS_soil_variables_by_species"
)
dir_create(res_path)

## ===============================
## 1) FILTER TAXA (optional)
## ===============================

ps <- prune_taxa(taxa_sums(ps) > 0, ps)

## ===============================
## 2) RELATIVE ABUNDANCE
## ===============================

ps_rela <- transform_sample_counts(ps, function(x) x / sum(x))

## ===============================
## 3) BRAY–CURTIS DISTANCE
## ===============================

bray_dist <- phyloseq::distance(ps_rela, method = "bray")

## ===============================
## 4) METADATA & SOIL VARIABLES
## ===============================

meta_df <- as(sample_data(ps_rela), "data.frame")

soil_vars <- c(
  "Clay", "Silt", "Sand", "pH", "EC",
  "NNO3", "NNH4", "Cl",
  "TotalCaCO3", "Active_lime", "OM",
  "TotalN", "P2O5", "K2O",
  "Na2O", "CaO", "MgO",
  "Cu", "Mn", "Fe", "Zn", "B", "TotalK"
)

missing <- setdiff(soil_vars, colnames(meta_df))
if (length(missing)) {
  stop(glue("Missing soil variables: {toString(missing)}"))
}

meta_df <- meta_df[
  match(labels(bray_dist), rownames(meta_df)),
  ,
  drop = FALSE
]

## ===============================
## 5) dbRDA
## ===============================

form_dbRDA <- as.formula(
  glue("bray_dist ~ {paste(soil_vars, collapse = ' + ')}")
)

dbRDA_res <- capscale(
  form_dbRDA,
  data = meta_df,
  add = TRUE,
  na.action = na.omit
)

## ===============================
## 6) MODEL TESTS
## ===============================

anova_overall <- anova(dbRDA_res, permutations = 999)
anova_terms   <- anova(dbRDA_res, by = "margin", permutations = 999)
vifs          <- vif.cca(dbRDA_res)

write.csv(as.data.frame(anova_overall),
          file = file.path(res_path, "dbRDA_ANOVA_overall.csv"))

write.csv(as.data.frame(anova_terms),
          file = file.path(res_path, "dbRDA_ANOVA_marginal.csv"))

write.csv(
  data.frame(Variable = names(vifs), VIF = vifs),
  file = file.path(res_path, "dbRDA_VIF.csv"),
  row.names = FALSE
)

## ===============================
## 7) VARIANCE EXPLAINED
## ===============================

eig_vals <- dbRDA_res$CCA$eig
percent_explained <- eig_vals / sum(dbRDA_res$tot.chi) * 100
pe <- round(percent_explained[1:2], 1)

r2 <- RsquareAdj(dbRDA_res)

subtitle_text <- glue(
  "Adj. R² = {round(r2$adj.r.squared, 3)}, p = {signif(anova_overall$`Pr(>F)`[1], 3)}"
)

## ===============================
## 8) SITE SCORES
## ===============================

sites <- scores(dbRDA_res, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("Sample")

colnames(sites)[2:3] <- c("dbRDA1", "dbRDA2")

plot_df <- sites %>%
  left_join(
    meta_df %>% rownames_to_column("Sample"),
    by = "Sample"
  )

## FORCE species as factor (IMPORTANT)
plot_df$species <- factor(plot_df$species)

write.csv(plot_df,
          file = file.path(res_path, "dbRDA_site_scores.csv"),
          row.names = FALSE)

## ===============================
## 9) SOIL VARIABLE ARROWS
## ===============================

env_arrows <- scores(dbRDA_res, display = "bp") %>%
  as.data.frame() %>%
  rownames_to_column("Variable")

colnames(env_arrows)[2:3] <- c("dbRDA1", "dbRDA2")

write.csv(env_arrows,
          file = file.path(res_path, "dbRDA_env_arrows.csv"),
          row.names = FALSE)

## ===============================
## 10) PLOT dbRDA (COLORED BY SPECIES)
## ===============================

p_dbRDA <- ggplot(plot_df, aes(dbRDA1, dbRDA2)) +
  
  geom_point(
    aes(color = species),
    size = 3,
    alpha = 0.9
  ) +
  
  scale_color_brewer(
    palette = "Dark2",
    name = "Artemisia species"
  ) +
  
  ggnewscale::new_scale_color() +
  
  geom_segment(
    data = env_arrows,
    aes(
      x = 0, y = 0,
      xend = dbRDA1, yend = dbRDA2
    ),
    arrow = arrow(length = unit(0.3, "cm")),
    linewidth = 0.8,
    color = "grey30"
  ) +
  
  geom_text_repel(
    data = env_arrows,
    aes(dbRDA1, dbRDA2, label = Variable),
    size = 3,
    color = "black",
    max.overlaps = Inf
  ) +
  
  theme_bw(base_size = 12) +
  labs(
    x = glue("dbRDA1 ({pe[1]}%)"),
    y = glue("dbRDA2 ({pe[2]}%)"),
    title = "dbRDA – Artemisia ITS microbiome",
    subtitle = subtitle_text
  )

print(p_dbRDA)

ggsave(
  filename = file.path(res_path, "dbRDA_BrayCurtis_soil_variables_by_species.pdf"),
  plot = p_dbRDA,
  width = 7,
  height = 6
)

ggsave(
  filename = file.path(res_path, "dbRDA_BrayCurtis_soil_variables_by_species.jpeg"),
  plot = p_dbRDA,
  width = 7,
  height = 6,
  dpi = 300
)

############################################################
## END
############################################################
