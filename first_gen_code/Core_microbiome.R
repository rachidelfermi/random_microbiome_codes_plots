# ────── Load Required Packages ──────
library(phyloseq)
library(microbiome)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(viridis)
library(writexl)
library(fs)

# ────── Set Parameters ──────
rm(list = ls())
set.seed(123)

type <- "Root"  # Change this to your group of interest
path <- "/home/bio/Genomics/dada2_github/rezoul_karim"
output_dir <- file.path(path, "result_and_plot", "core_output")
dir_create(output_dir)

# ────── Set Working Directory and Load Data ──────
setwd(path)
ps <- readRDS("phyloseq.rds")
sample_data(ps)
# ────── Subset and Prepare Data ──────
ps_sub <- subset_samples(ps, species == "AH")

sample_data(ps_sub)

ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
ps_rel <- microbiome::transform(ps_sub, "compositional")


# ────── Identify Core Members ──────
core_microbiome <- core(ps_rel, detection = 0.001, prevalence = 0.2)

# ────── Extract and Save Core Microbiota Table ──────
asv_table <- as.data.frame(otu_table(core_microbiome))
taxonomy_table <- as.data.frame(phyloseq::tax_table(core_microbiome))
core_microbiota_table <- cbind(asv_table, taxonomy_table)

write.csv(core_microbiota_table,
          file = file.path(output_dir, paste0("AH_core_microbiota_detection_0.001_prevalence_0.2_low_criteria", type, ".csv")),
          row.names = TRUE)

# ────── Core Composition Plots ──────
p_bar <- plot_bar(core_microbiome, fill = "Phylum")
ggsave(file.path(output_dir, paste0("core_composition_barplot_", type, ".jpeg")), plot = p_bar, width = 10, height = 8, dpi = 300)
ggsave(file.path(output_dir, paste0("core_composition_barplot_", type, ".svg")), plot = p_bar, width = 10, height = 8)

p_matrix <- plot_core(core_microbiome, prevalences = seq(0.1, 1, 0.1), detections = 10^seq(-3, 0, 0.1))
ggsave(file.path(output_dir, paste0("core_composition_matrixplot_", type, ".jpeg")), plot = p_matrix, width = 10, height = 8, dpi = 300)
ggsave(file.path(output_dir, paste0("core_composition_matrixplot_", type, ".svg")), plot = p_matrix, width = 10, height = 8)

# ────── Core Heatmap ──────
core_taxa <- core_members(ps_rel, detection = 0.0001, prevalence = 0.2)
ps_core <- prune_taxa(core_taxa, ps_rel)
abund_mat <- as.matrix(otu_table(ps_core))
abund_mat <- abund_mat[order(rowSums(abund_mat), decreasing = TRUE), ]

pheatmap::pheatmap(
  abund_mat, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
  fontsize_row = 8, fontsize_col = 6,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  main = "Core Microbiome Heatmap",
  filename = file.path(output_dir, paste0("core_heatmap_scaled_", type, ".jpeg")),
  width = 12, height = 10
)
dev.off()
# ────── Detection Threshold Lineplot ──────
det <- c(0, 0.001, 0.005, 0.02, 0.05, 0.2)
prevalences <- seq(0.05, 1, 0.05)

p_line <- plot_core(ps_rel, prevalences = prevalences, detections = det, plot.type = "lineplot") +
  xlab("Detection Threshold (Relative Abundance %)") +
  ylab("Number of Core Taxa") +
  theme_minimal(base_size = 12)

ggsave(file.path(output_dir, paste0("core_detection_lineplot_", type, ".jpeg")), plot = p_line, width = 10, height = 7, dpi = 300)
ggsave(file.path(output_dir, paste0("core_detection_lineplot_", type, ".svg")), plot = p_line, width = 10, height = 7)

# ────── Heatmap - Gray Palette ──────
gray_palette <- gray.colors(5)
detections <- round(10^seq(log10(0.01), log10(0.2), length = 9), 3)
min_prev <- prevalence(ps_rel, sort = TRUE)[100]

p_gray <- plot_core(ps_rel, plot.type = "heatmap", colours = gray_palette,
                    prevalences = prevalences, detections = detections,
                    min.prevalence = min_prev) +
  labs(x = "Detection Threshold (Relative Abundance %)", y = "Taxa") +
  theme(axis.text.y = element_text(size = 8, face = "italic"))

ggsave(file.path(output_dir, paste0("core_heatmap_gray_", type, ".jpeg")), plot = p_gray, width = 12, height = 10, dpi = 300)
ggsave(file.path(output_dir, paste0("core_heatmap_gray_", type, ".svg")), plot = p_gray, width = 12, height = 10)

# ────── Heatmap - Spectral Palette ──────
max_det <- round(max(abundances(ps_sub)) / 10, -1)
if (max_det < 50) max_det <- 50
detections_abs <- seq(from = 50, to = max_det, by = 100)

p_spectral <- plot_core(ps_sub,
                        plot.type = "heatmap",
                        prevalences = prevalences,
                        detections = detections_abs,
                        colours = rev(brewer.pal(5, "Spectral")),
                        min.prevalence = 0.2,
                        horizontal = TRUE) +
  theme(axis.text.x = element_text(size = 8, face = "italic", hjust = 1))

ggsave(file.path(output_dir, paste0("core_heatmap_spectral_", type, ".jpeg")), plot = p_spectral, width = 12, height = 10, dpi = 300)
ggsave(file.path(output_dir, paste0("core_heatmap_spectral_", type, ".svg")), plot = p_spectral, width = 12, height = 10)

# ────── Heatmap - Genus Level ──────
ps_genus <- aggregate_taxa(ps_rel, "Genus")
ps_genus <- subset_taxa(ps_genus, Genus != "Unknown")

p_genus <- plot_core(ps_genus,
                     plot.type = "heatmap",
                     colours = rev(brewer.pal(5, "RdBu")),
                     prevalences = prevalences,
                     detections = round(10^seq(log10(1e-5), log10(0.2), length = 10), 3),
                     min.prevalence = 0.5) +
  theme(axis.text.x = element_text(angle = 90),
        axis.text.y = element_text(face = "italic"))

ggsave(file.path(output_dir, paste0("core_heatmap_genus_", type, ".jpeg")), plot = p_genus, width = 12, height = 10, dpi = 300)
ggsave(file.path(output_dir, paste0("core_heatmap_genus_", type, ".svg")), plot = p_genus, width = 12, height = 10)

# ────── Save Core Taxa Taxonomy Table ──────
core_tax <- as.data.frame(phyloseq::tax_table(ps_core))
write.csv(core_tax,
          file.path(output_dir, paste0("core_taxa_taxonomy_", type, ".csv")),
          row.names = TRUE)

cat("✅ All core microbiome plots and tables saved for type:", type, "\n→", output_dir, "\n")

