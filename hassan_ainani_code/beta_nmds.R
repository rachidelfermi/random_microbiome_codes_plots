#!/usr/bin/env Rscript
## ==========================================================
## Parkinson Gut Microbiome — Beta Diversity (NMDS, Bray–Curtis)
## - Gut only
## - PERMANOVA: Condition + Region
## - Outputs:
##   1️⃣ Country NMDS (long row)
##   2️⃣ Global (color = Country, shape = Condition)
##   3️⃣ Global (color = Condition only)
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(phyloseq)
  library(vegan)
  library(RColorBrewer)
})

## ---------------- Paths & input ---------------- ##
path <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
setwd(path)
ps <- readRDS("physeq_obj_PRK.rds")

## ---------------- Subset: Gut samples ---------------- ##
ps <- subset_samples(ps, Origin == "Gut")
ps <- prune_samples(sample_sums(ps) > 1000, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

## ---------------- Settings ---------------- ##
dist_method <- "bray"
out_dir <- file.path(path, "result_and_plot", "Beta_diversity", "NMDS")
fs::dir_create(out_dir)

## ---------------- Transform & distance ---------------- ##
ps_rela <- transform_sample_counts(ps, function(x) x / sum(x))
ps_rela <- prune_samples(sample_sums(ps_rela) > 0, ps_rela)
dist_obj <- phyloseq::distance(ps_rela, method = dist_method)

## ---------------- Metadata ---------------- ##
meta <- data.frame(sample_data(ps_rela))

## ---------------- PERMANOVA ---------------- ##
if ("Region" %in% colnames(meta)) {
  adonis_formula <- as.formula("dist_obj ~ Condition + Region")
} else {
  adonis_formula <- as.formula("dist_obj ~ Condition")
}
perm_res <- vegan::adonis2(adonis_formula, data = meta, permutations = 999)
R2 <- round(perm_res$R2[1], 3)
pval <- perm_res$`Pr(>F)`[1]
title_text <- paste0("PERMANOVA (", dist_method, "): R² = ", R2, ", p = ", signif(pval, 3))
write.csv(as.data.frame(perm_res),
          file.path(out_dir, "PERMANOVA_results.csv"), row.names = TRUE)

## ---------------- NMDS ordination ---------------- ##
set.seed(123)
nmds_res <- vegan::metaMDS(dist_obj, k = 2, trymax = 100)
stress <- round(nmds_res$stress, 3)
points_nmds <- as.data.frame(nmds_res$points)
colnames(points_nmds) <- c("x", "y")

## ---------------- Merge metadata ---------------- ##
dup_cols <- intersect(colnames(points_nmds), colnames(meta))
meta <- meta[, !colnames(meta) %in% dup_cols, drop = FALSE]
points_nmds <- cbind(points_nmds, meta)
points_nmds$Condition <- factor(points_nmds$Condition, levels = c("Control", "Pd"))
points_nmds$Country <- factor(points_nmds$Country)

## ---------------- Palette ---------------- ##
country_lvls <- levels(points_nmds$Country)
country_cols <- RColorBrewer::brewer.pal(n = max(7, length(country_lvls)), "Set2")[seq_along(country_lvls)]
names(country_cols) <- country_lvls

## ==========================================================
## 1️⃣ Country NMDS (facet, 1 row)
## ==========================================================
p_nmds_country <- ggplot(points_nmds, aes(x = x, y = y, fill = Condition)) +
  geom_point(alpha = 0.8, size = 4, shape = 21, color = "black") +
  stat_ellipse(aes(color = Condition), type = "t", linetype = 2, level = 0.68) +
  scale_fill_manual(values = c("Control" = "#1F77B4", "Pd" = "#D62728")) +
  scale_color_manual(values = c("Control" = "#1F77B4", "Pd" = "#D62728")) +
  facet_wrap(~ Country, ncol = length(unique(points_nmds$Country))) +
  labs(title = paste0("NMDS (Bray) Stress = ", stress, " | ", title_text),
       x = "NMDS 1", y = "NMDS 2") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
        strip.text = element_text(face = "bold", size = 12))
ggsave(file.path(out_dir, "NMDS_Country_LongRow_PDvsControl.png"),
       p_nmds_country, width = 18, height = 7, dpi = 300)
saveRDS(p_nmds_country, file.path(out_dir, "NMDS_Country_LongRow_PDvsControl.rds"))

## ==========================================================
## 2️⃣ Global NMDS (color = Country, shape = Condition)
## ==========================================================
p_nmds_global_country <- ggplot(points_nmds, aes(x = x, y = y, color = Country, shape = Condition)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_color_manual(values = country_cols) +
  scale_shape_manual(values = c("Control" = 21, "Pd" = 24)) +
  labs(title = paste0("NMDS (Bray) Stress = ", stress, " | ", title_text),
       x = "NMDS 1", y = "NMDS 2", color = "Country", shape = "Condition") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
ggsave(file.path(out_dir, "NMDS_Global_ColorCountry_ShapeCondition.png"),
       p_nmds_global_country, width = 10, height = 8, dpi = 300)
saveRDS(p_nmds_global_country, file.path(out_dir, "NMDS_Global_ColorCountry_ShapeCondition.rds"))

## ==========================================================
## 3️⃣ Global NMDS (color = Condition only)
## ==========================================================
p_nmds_global_condition <- ggplot(points_nmds, aes(x = x, y = y, fill = Condition)) +
  geom_point(alpha = 0.8, size = 4, shape = 21, color = "black") +
  scale_fill_manual(values = c("Control" = "#1F77B4", "Pd" = "#D62728")) +
  labs(title = paste0("NMDS (Bray) Stress = ", stress, " | ", title_text),
       x = "NMDS 1", y = "NMDS 2", fill = "Condition") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
ggsave(file.path(out_dir, "NMDS_Global_ColorCondition.png"),
       p_nmds_global_condition, width = 10, height = 8, dpi = 300)
saveRDS(p_nmds_global_condition, file.path(out_dir, "NMDS_Global_ColorCondition.rds"))

## ---------------- Console messages ---------------- ##
message("✅ NMDS analysis complete")
message("   PERMANOVA (Condition + Region): R² = ", R2, ", p = ", signif(pval, 3))
message("   NMDS Stress = ", stress)
message("   Outputs saved in: ", out_dir)
