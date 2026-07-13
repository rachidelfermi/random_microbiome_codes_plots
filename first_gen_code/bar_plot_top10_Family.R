library(phyloseq)
library(dplyr)
library(fs)

# --- Parameters ---
CONTROL_PATTERNS <- c(
  "negative\\s*control", "positive\\s*control", "\\bcontrol\\b",
  "\\bblank\\b", "^nc$", "^pc$", "pos.*control", "neg.*control"
)

path <- "/home/bio/Genomics/dada2_github/melvin/species"
setwd(path)
fs::dir_create(file.path(path, "result_and_plot", "Base_diversity", "composition_plot"))

# --- Load ---
ps <- readRDS("phyloseq_obj_mammal.rds")

# --- Step 1: remove low-read samples ---
ps <- prune_samples(sample_sums(ps) > 2, ps)

# --- Step 2: detect controls (in metadata + names) ---
pattern <- paste(CONTROL_PATTERNS, collapse = "|")
meta <- as(sample_data(ps), "data.frame")

is_control <- apply(meta, 1, function(x)
  any(grepl(pattern, tolower(as.character(x)), perl = TRUE))
)
# also check sample names
is_control <- is_control | grepl(pattern, tolower(sample_names(ps)))

# --- Step 3: prune controls ---
ps <- prune_samples(!is_control, ps)          # remove controls

sample_data(ps)
rank_names(ps)
tax_level <- "Species"   # Options: Phylum "Family", "Genus", Species etc.
# Grouping
group <- "Campaign" #Campaign #Location
method <- "mammal"  # Root  Rhizosphere
physeq_obj <- ps
#physeq_obj <- subset_samples(ps, Plant == method)
physeq_obj
sample_data(physeq_obj)$group <- sample_data(physeq_obj)[[group]]
sample_data(physeq_obj)$group <- trimws(sample_data(physeq_obj)$group)
unique(sample_data(physeq_obj)$group)
# Transform to relative abundance
physeq_obj <- microbiome::transform(physeq_obj, "compositional")

# Aggregate to desired taxonomic level
ps_clr <- tax_glom(physeq_obj, taxrank = tax_level)
graph <- psmelt(ps_clr)

# Convert to character
graph[[tax_level]] <- as.character(graph[[tax_level]])

# Define color palette
mypal <- c(
  "1" = "#024CAA", "2" = "#F95454", "3" = "#347928", "4" = "#984EA3", "5" = "#FF7F00",
  "6" = "#FFFF33", "7" = "#A65628", "8" = "#F781BF", "9" = "#5C9599",
  "10" = "#66C2A5", "11" = "#8DA0CB", "12" = "#E78AC3", "13" = "#A6D854",
  "14" = "#6A3D9A", "15" = "#E5C494", "16" = "#1F78B4", "17" = "#FC8D62",
  "18" = "#66C2A5", "19" = "#E41A1C", "Others" = "#CCCCCC"
)

# Identify top 19 taxa
taxa_abundance <- sort(tapply(graph$Abundance, graph[[tax_level]], sum), decreasing = TRUE)
top_taxa <- names(taxa_abundance)[1:19]

# Dynamic palette
dynamic_palette <- setNames(mypal[1:length(top_taxa)], top_taxa)
dynamic_palette["Others"] <- mypal["Others"]

# Assign "Others"
graph[[tax_level]][!(graph[[tax_level]] %in% top_taxa)] <- "Others"
graph[[tax_level]] <- factor(graph[[tax_level]], levels = c(top_taxa, "Others"))

# Merge metadata if necessary
if (!group %in% colnames(graph)) {
  sample_data_df <- as.data.frame(sample_data(ps_clr))
  graph <- merge(graph, sample_data_df, by.x = "Sample", by.y = "row.names", all.x = TRUE)
}

# Normalize by group
graph_site <- graph %>%
  group_by(group) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

#--------------------- Plot --------------------#
spatial_plot_after <- ggplot(graph_site, aes_string(x = "group", y = "Abundance", fill = tax_level)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "", x = group, y = "Relative Abundance (%)") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 15),
    axis.text = element_text(size = 15, face = "bold", color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 13, face = "italic"),
    legend.title = element_text(size = 12, face = "bold")
  ) +
  scale_fill_manual(values = dynamic_palette) +
  ylim(0, 1)
spatial_plot_after
#--------------------- Save --------------------#
file_name <- file.path(alppath, paste0("taxonomy_", group, "_", tax_level,"_",method))
# Save as JPEG (for quick viewing)
ggsave(paste0(file_name, ".jpeg"), plot = spatial_plot_after, width = 11, height = 7, dpi = 300)

# Save as SVG (vector format - publication quality)
ggsave(paste0(file_name, ".svg"), plot = spatial_plot_after, width = 11, height = 7)

# Save as TIFF (high-resolution raster - journal submission)
ggsave(paste0(file_name, ".tiff"), plot = spatial_plot_after, width = 9, height = 7, dpi = 600, compression = "lzw")
# Also save the ggplot object as RDS
saveRDS(spatial_plot_after, paste0(file_name, ".rds"))

