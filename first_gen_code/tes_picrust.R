# Load required libraries
library(phyloseq)
library(tidyverse)
library(readr)
library(ggpicrust2)
library(ALDEx2)
library(pheatmap)
library(tibble)
library(ggprism)
library(patchwork)
library(GGally)

# ------------------ 1. Set working directory ----------------------------
path <- "/home/bio/Genomics/dada2_github/bulbul/results/16s"
setwd(path)

# Load phyloseq object
ps <- readRDS("physeq_obj_16S.rds")

# Convert KO to KEGG pathway abundance
kegg_abundance <- ko2kegg_abundance("./picrust2/picrust2_out/KO_metagenome_out/pred_metagenome_unstrat.tsv")

# Subset for root and rhizosphere samples
ps_sub <- subset_samples(ps, Type %in% c("root", "rhisopehere"))
metadata <- sample_data(ps_sub) %>% data.frame() %>% rownames_to_column("SampleID")
metadata <- metadata[metadata$Type %in% c("root", "rhisopehere"), ]
kegg_abundance2 <- kegg_abundance[, metadata$SampleID]

# Group factor for ALDEx2
Group <- factor(metadata$Type)
Level <- levels(Group)

# ------------------ 2. ALDEx2 differential abundance analysis ----------------------------

# CLR transformation
ALDEx2_object <- aldex.clr(round(kegg_abundance2), metadata$Type)

# Statistical tests
ALDEx2_results <- aldex.ttest(ALDEx2_object, paired.test = FALSE)
ALDEx2_effect <- aldex.effect(ALDEx2_object)

# Combine test results
p_values_df <- data.frame(
  feature = rep(rownames(ALDEx2_results), 2),
  method = rep(c("ALDEx2_Welch's t test", "ALDEx2_Wilcoxon rank test"), each = nrow(ALDEx2_results)),
  group1 = Level[1],
  group2 = Level[2],
  p_values = c(ALDEx2_results$we.ep, ALDEx2_results$wi.ep),
  effect = rep(ALDEx2_effect$effect, 2)
)

# Adjust p-values using FDR
adjusted_p_values <- data.frame(
  feature = p_values_df$feature,
  p_adjust = p.adjust(p_values_df$p_values, method = "fdr")
)

# Merge results
ko_ALDEx_result <- cbind(p_values_df, p_adjust = adjusted_p_values$p_adjust)
write.csv(ko_ALDEx_result, "ALDEx2_full_results.csv", row.names = FALSE)

# Filter significant results
ko_ALDEx_result_sig <- ko_ALDEx_result %>%
  filter(method == "ALDEx2_Wilcoxon rank test", p_adjust < 0.005)
write.csv(ko_ALDEx_result_sig, "ALDEx2_significant_results.csv", row.names = FALSE)

# ------------------ 3. Pathway annotation ----------------------------

ko_ann <- pathway_annotation(pathway = "KO", daa_results_df = ko_ALDEx_result_sig, ko_to_kegg = TRUE)
write.csv(ko_ann, "KO_annotations.csv", row.names = FALSE)

# Construct merged pathway label
pathway_table <- ko_ann %>%
  na.omit() %>%
  mutate(Level_123 = paste0(pathway_class, " - ", pathway_map))
rownames(pathway_table) <- pathway_table$feature

# Subset relative abundance
kegg_abundance3 <- kegg_abundance2[pathway_table$feature, ]
relative_abundance <- sweep(kegg_abundance3, 2, colSums(kegg_abundance3), "/")

# Merge with annotations
table <- merge(pathway_table, relative_abundance, by = "row.names")
rownames(table) <- table$Level_123

write.csv(table, "merged_pathway_abundance_table.csv", row.names = TRUE)

# ------------------ 4. Quick heatmap ----------------------------
p1 <- pheatmap(table[, 14:ncol(table)])
ggsave("quick_heatmap.tiff", p1, dpi = 300, width = 10, height = 8)
ggsave("quick_heatmap.pdf", p1, width = 10, height = 8)

# ------------------ 5. Annotated heatmap ----------------------------
annotation_row <- data.frame(
  row.names = rownames(table),
  p_adjust = table$p_adjust,
  Effect = table$effect
)[order(table$effect), , drop = FALSE]

annotation_col <- data.frame(
  row.names = metadata$SampleID,
  Site = metadata$Type
)
annotation_col$Site <- factor(annotation_col$Site, levels = c("root", "rhisopehere"))
annotation_col <- annotation_col[order(annotation_col$Site), , drop = FALSE]

ann_colors <- list(
  p_adjust = colorRampPalette(c("white", "green"))(100),
  Effect = colorRampPalette(c("red", "white", "blue"))(100),
  Site = c("root" = "orange", "rhisopehere" = "purple")
)

df <- table[, 14:ncol(table)]
valid_rows <- intersect(rownames(annotation_row), rownames(df))
valid_cols <- intersect(rownames(annotation_col), colnames(df))
df <- df[valid_rows, valid_cols]

p2 <- pheatmap(
  mat = as.matrix(df),
  color = colorRampPalette(c("blue", "white", "red"))(100),
  annotation_col = annotation_col,
  annotation_row = annotation_row,
  annotation_colors = ann_colors,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_col = 8,
  gaps_row = 21,
  legend = TRUE,
  border_color = NA
)

ggsave("annotated_heatmap.tiff", p2$gtable, dpi = 300, width = 12, height = 10)
ggsave("annotated_heatmap.pdf", p2$gtable, width = 12, height = 10)

# ------------------ 6. Bar plot of effect sizes ----------------------------
lev <- pathway_table[order(pathway_table$effect), "Level_123"]
pathway_table$Level_123 <- factor(pathway_table$Level_123, levels = lev)

barplot <- pathway_table %>%
  mutate(Group = if_else(effect > 0, "root", "rhisopehere")) %>%
  filter(abs(effect) > 3) %>%
  ggplot(aes(x = effect, y = Level_123, fill = Group)) +
  geom_col() +
  theme_classic() +
  labs(y = NULL, x = "Effect size") +
  scale_x_continuous(limits = c(-7, 7), breaks = seq(-7, 7, by = 2))

ggsave("effect_size_barplot.tiff", barplot, dpi = 300, width = 10, height = 8)
ggsave("effect_size_barplot.pdf", barplot, width = 10, height = 8)

# ------------------ 7. Pathway error bar plot (Top 30) ----------------------------
Top30 <- ko_ann %>% arrange(p_adjust) %>% head(30)
write.csv(Top30, "top30_pathways.csv", row.names = FALSE)

kegg_abundance_t30 <- kegg_abundance2[rownames(kegg_abundance2) %in% Top30$feature, ]

p3 <- pathway_errorbar(
  abundance = kegg_abundance_t30,
  daa_results_df = Top30,
  Group = metadata$Type,
  ko_to_kegg = TRUE,
  p_values_threshold = 0.05,
  order = "pathway_class",
  select = NULL,
  p_value_bar = TRUE
)

ggsave("pathway_errorbar_plot.tiff", p3, dpi = 300, width = 12, height = 8)
ggsave("pathway_errorbar_plot.pdf", p3, width = 12, height = 8)
# Create output directory
# Create output directory if it doesn't exist
if (!dir.exists("picrust2")) dir.create("picrust2")

# Save data tables
write.csv(ko_ALDEx_result, "picrust2/ALDEx2_full_results.csv", row.names = FALSE)
write.csv(ko_ALDEx_result_sig, "picrust2/ALDEx2_significant_results.csv", row.names = FALSE)
write.csv(ko_ann, "picrust2/KO_annotations.csv", row.names = FALSE)
write.csv(table, "picrust2/merged_pathway_abundance_table.csv", row.names = TRUE)
write.csv(Top30, "picrust2/top30_pathways.csv", row.names = FALSE)

# Save quick heatmap
ggsave("picrust2/quick_heatmap.tiff", p1, dpi = 300, width = 10, height = 8)
ggsave("picrust2/quick_heatmap.pdf", p1, width = 10, height = 8)
ggsave("picrust2/quick_heatmap.jpeg", p1, dpi = 300, width = 10, height = 8)

# Save annotated heatmap
ggsave("picrust2/annotated_heatmap.tiff", p2$gtable, dpi = 300, width = 15, height = 10)
ggsave("picrust2/annotated_heatmap.pdf", p2$gtable, width = 15, height = 10)
ggsave("picrust2/annotated_heatmap.jpeg", p2$gtable, dpi = 300, width = 15, height = 10)

# Save effect size barplot
ggsave("picrust2/effect_size_barplot.tiff", barplot, dpi = 300, width = 10, height = 8)
ggsave("picrust2/effect_size_barplot.pdf", barplot, width = 10, height = 8)
ggsave("picrust2/effect_size_barplot.jpeg", barplot, dpi = 300, width = 10, height = 8)


