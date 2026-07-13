# Load libraries
library(tidyverse)
library(readr)
library(pheatmap)
library(ComplexHeatmap)

# Load metadata
metadata <- read_delim("Metadata_AD.csv", delim = ";", trim_ws = TRUE)
metadata$Groups <- metadata$ExperimentalGroup
metadata_df <- as.data.frame(metadata)
rownames(metadata_df) <- metadata_df$GroupCode

# Load KO count data
ko_counts <- read_delim(paste0(funcpath, "functional_prediction_counts.txt"), delim = "\t")

# Extract KO annotations
ko_annotations <- ko_counts %>%
  select(KO, description)

# Prepare KO abundance matrix
ko_mat <- as.data.frame(ko_counts)
rownames(ko_mat) <- ko_mat$KO
ko_mat$KO <- NULL

# Drop annotation columns for matrix
ko_mat <- ko_mat[, !colnames(ko_mat) %in% c("description", "level1", "level2", "level3")]

# Ensure column names match metadata
# Fix column names: remove "X" prefix to match metadata sample names
colnames(ko_mat) <- gsub("^X", "", colnames(ko_mat))  # e.g., X01 → 01
colnames(ko_mat) <- gsub("\\.", "-", colnames(ko_mat)) 
# Step 2: Create a name map: names = SampleID, values = GroupCode
sample_map <- setNames(metadata_df$GroupCode, metadata_df$SampleID)

# Step 3: Rename ko_mat columns from SampleID → GroupCode
colnames(ko_mat) <- sample_map[colnames(ko_mat)]

ko_mat <- ko_mat[, rownames(metadata_df)]


# ─────────────────────────────────────────────────────────────
# Step 1: Select Top 30 most abundant KOs
# ─────────────────────────────────────────────────────────────
top30_features <- names(sort(rowSums(ko_mat), decreasing = TRUE))[1:30]
ko_mat_top30 <- ko_mat[top30_features, ]

# ─────────────────────────────────────────────────────────────
# Step 2: Create row annotations using KEGG descriptions
# ─────────────────────────────────────────────────────────────

# Extract KO descriptions for the top 30 features
top30_annot <- ko_annotations %>%
  filter(KO %in% top30_features) %>%
  column_to_rownames("KO")

# Combine KO ID and description to ensure unique row labels
top30_labels <- paste0(rownames(top30_annot), ": ", top30_annot$description)
names(top30_labels) <- rownames(top30_annot)

# Apply combined labels as rownames in ko_mat_top30
rownames(ko_mat_top30) <- top30_labels[rownames(ko_mat_top30)]

# ─────────────────────────────────────────────────────────────
# Step 3: Create column annotation using metadata (by Groups)
# ─────────────────────────────────────────────────────────────

# Create annotation data frame using the Groups column
annotation_col <- data.frame(
  Groups = metadata_df$Groups
)
rownames(annotation_col) <- rownames(metadata_df)  # ensure names match sample IDs

# Subset sample names
alz_samples <- rownames(annotation_col)[annotation_col$Groups == "Alzheimer"]
control_samples <- rownames(annotation_col)[annotation_col$Groups == "Control"]

# Subset the matrix
ko_mat_alz <- ko_mat_top30[, alz_samples]
ko_mat_ctrl <- ko_mat_top30[, control_samples]

# Combine with a column of NA to create a visible gap
ko_mat_split <- cbind(ko_mat_alz, GAP = NA, ko_mat_ctrl)

# Update annotation_col to match new combined matrix
annotation_col_split <- data.frame(
  Groups = c(rep("Alzheimer", length(alz_samples)), NA, rep("Control", length(control_samples)))
)
rownames(annotation_col_split) <- colnames(ko_mat_split)

# Define annotation colors
ann_colors <- list(
  Groups = c("Alzheimer" = "orange", "Control" = "purple")
)

# ─────────────────────────────────────────────────────────────
# Step 4: Plot ComplexHeatmap-style heatmap with pheatmap
# ─────────────────────────────────────────────────────────────

pdf("Top30_KOs_Alz_vs_Control.pdf", width = 18, height = 10)
pheatmap::pheatmap(
  mat = as.matrix(ko_mat_split),
  color = colorRampPalette(c("blue", "white", "red"))(100),
  annotation_col = annotation_col_split,
  annotation_colors = ann_colors,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 13,
  fontsize_col = 10,
  fontface_row = "bold",
  fontface_col = "bold",
  border_color = NA,
  main = "Top 30 Most Abundant KOs - Alzheimer vs Control"
)
dev.off()
jpeg("Top30_KOs_Alz_vs_Control.jpeg", width = 6000, height = 2500, res = 300)
pheatmap::pheatmap(
  mat = as.matrix(ko_mat_split),
  color = colorRampPalette(c("blue", "white", "red"))(100),
  annotation_col = annotation_col_split,
  annotation_colors = ann_colors,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 13,
  fontsize_col = 10,
  fontface_row = "bold",
  fontface_col = "bold",
  border_color = NA,
  main = "Top 30 Most Abundant KOs - Alzheimer vs Control"
)
dev.off()
svg("Top30_KOs_Alz_vs_Control.svg", width = 12, height = 10)
pheatmap::pheatmap(
  mat = as.matrix(ko_mat_split),
  color = colorRampPalette(c("blue", "white", "red"))(100),
  annotation_col = annotation_col_split,
  annotation_colors = ann_colors,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 13,
  fontsize_col = 10,
  fontface_row = "bold",
  fontface_col = "bold",
  border_color = NA,
  main = "Top 30 Most Abundant KOs - Alzheimer vs Control"
)
dev.off()




library(ComplexHeatmap)
library(circlize)

# Combine matrix properly without NA/GAP
ko_mat_split <- cbind(ko_mat_alz, ko_mat_ctrl)  # No GAP column

# Update annotation to match new matrix
annotation_col_split <- data.frame(
  Groups = c(rep("Alzheimer", ncol(ko_mat_alz)), rep("Control", ncol(ko_mat_ctrl)))
)
rownames(annotation_col_split) <- colnames(ko_mat_split)

# Define top annotation
top_anno <- HeatmapAnnotation(
  Groups = annotation_col_split$Groups,
  col = list(Groups = c("Alzheimer" = "orange", "Control" = "purple"))
)

# Create color scale


# Create heatmap
p <- Heatmap(
  as.matrix(ko_mat_split),
  name = "Z-score",
  top_annotation = HeatmapAnnotation(
    Groups = annotation_col_split$Groups,
    col = list(Groups = c("Alzheimer" = "orange", "Control" = "purple"))
  ),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontface = "bold", fontsize = 8),
  column_names_gp = gpar(fontface = "bold", fontsize = 6),
  column_title = "Top 30 Most Abundant KOs (Tax4Fun2)",
  column_title_gp = gpar(fontsize = 12, fontface = "bold")
)

# Draw the heatmap with all legends on the right
draw(p, heatmap_legend_side = "right", annotation_legend_side = "right")
