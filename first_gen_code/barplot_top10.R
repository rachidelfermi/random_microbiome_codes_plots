# Load necessary libraries
library(phyloseq)
library(ggplot2)
library(microbiome)
library(dplyr)

# Define a fixed palette with the top 10 taxa and "Others"
# Define your custom palette for top 10 taxa and "Others"
 mypal1 <- c(
   "1" = "#024CAA","2" = "#F95454","3" = "#347928","4" = "#984EA3","5" = "#FF7F00",
   "6" = "#FFFF33","7" = "#A65628","8" = "#F781BF","9" = "#5C9599",
   "10" = "#66C2A5","11" = "#8DA0CB","12" = "#E78AC3","13" = "#A6D854",
   "14" = "#6A3D9A","15" = "#E5C494","16" = "#1F78B4","17" = "#FC8D62",
   "18" = "#66C2A5","19" = "#E41A1C","Others" = "#CCCCCC" )
 
 mypal11 <- c(
   "1"        = "#2CA02C",  # Green
   "2"    = "#E41A1C",  # Red
   "3"      = "#FF7F0E",  # Orange
   "4"     = "#1F77B4",  # Blue
   "5"           = "#7F7F7F",  # Gray
   "6"             = "#9467BD",  # Purple
   "7"      = "#17BECF",  # Cyan / Teal
   "8"      = "#8C564B",  # Brown
   "9"          = "#BCBD22",  # Yellow-green
   "10"      = "#AEC7E8",  # Light blue
   "11"         = "#D62728",  # Dark red
   "12"                = "#C7C7C7",  # Light gray
   "13"        = "#F781BF",  # Pink
   "14"              = "#1F78B4",  # Darker blue
   "Others"                     = "#CAB2D6"   # Light gray for "others"
 )

get_palette <- function(n) {
  if (n <= 1) {
    stop("n should be greater than 1 to include the 'Others' category.")
  }
  
  # Select the top n-1 colors plus "Others" color
  c(mypal1[1:(n - 1)], "Others" = mypal1["Others"])
}

# Example usage:
#mypal <- get_palette(10)  # Will return the top 4 colors plus "Others"
path<-"/home/bio/Genomics/dada2_github/melvin/mammal"
setwd(path)
result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
res1path <- paste(result_path,"/Base_diversity_16s",sep = "")
fs::dir_create(res1path)
alppath = paste(res1path,"/composition_plot",sep = "")
dir.create(alppath)
physeq_obj = base::readRDS("phyloseq_mammal.rds")

#sample_data(physeq_obj)$Category <- trimws(sample_data(physeq_obj)$Category)
physeq_obj <- prune_samples(sample_sums(physeq_obj) > 0, physeq_obj)
colnames(sample_data(physeq_obj))
unique(sample_data(physeq_obj)$Location)
#phyloseq_Nitraria_retusa_merged_by_site.rds
#phyloseq_Searsia_tripartita_merged_by_site.rds
#phyloseq_Lavandula_coronopifolia_merged_by_site.rds
#phyloseq_Lycium_intricatum_merged_by_site.rds
method <- "mammal" 
group <- "Location"
sample_data(physeq_obj)$group <- sample_data(physeq_obj)$Location
physeq_LC <- physeq_obj
#physeq_LC <- subset_samples(physeq_obj, Type == method)
sample_data(physeq_LC)$group
# Fix taxonomy and transform the phyloseq object to relative abundance
#physeq_obj <- tax_fix(physeq_obj)
physeq_obj <- microbiome::transform(physeq_LC, "compositional")

# Aggregate taxa at Phylum level
ps_clr_phyl <- tax_glom(physeq_obj, taxrank = "Phylum")

# Melt the phyloseq object for easier manipulation in ggplot
graph <- psmelt(ps_clr_phyl)

# Convert Phylum to character to allow modifications
graph$Phylum <- as.character(graph$Phylum)
unique(graph$Phylum)
# Sort phyla by abundance and create a dynamic rank-based palette
taxa_abundance <- sort(tapply(graph$Abundance, graph$Phylum, sum), decreasing = TRUE)
top_phyla <- names(taxa_abundance)[1:10]  # Get top 10 phyla by abundance

# Create a dynamic palette by assigning colors to the most abundant phyla
dynamic_palette <- setNames(mypal1[1:length(top_phyla)], top_phyla)

# Add "Others" color to the palette
dynamic_palette["Others"] <- mypal1["Others"]

# Plot before grouping with the dynamic palette
spatial_plot_before <- ggplot(graph, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Relative Abundance by Sample - Before Grouping", x = "Sample", y = "Relative Abundance (%)") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 15),
    axis.text = element_text(size = 15, face = "bold", color = "black"),
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, face = "bold", color = "black"),
    axis.title = element_text(size = 15, face = "bold", color = "black"),
    legend.text = element_text(size = 13, face = "italic", color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black")
  ) +
  guides(fill = guide_legend(ncol = 1)) +
  scale_fill_manual(values = dynamic_palette)  # Apply dynamic palette
spatial_plot_before
# Save the plot before grouping
#paste0(alppath,group,"_", methode, "_violen")
#ggsave(paste0("results/taxa_all_", method, ".jpeg"), plot = spatial_plot_before, width = 10, height = 6)

# Group phyla not in the top 10 as "Others"
graph$Phylum[!(graph$Phylum %in% top_phyla)] <- "Others"

# Ensure Phylum is a factor with "Others" as the last level
graph$Phylum <- factor(graph$Phylum, levels = c(top_phyla, "Others"))

# Merge the Site information if not already present
if (!group %in% colnames(graph)) {
  sample_data_df <- as.data.frame(sample_data(ps_clr_phyl))
  graph <- merge(graph, sample_data_df, by.x = "Sample", by.y = "row.names", all.x = TRUE)
}

# Now, calculate the mean relative abundance for each Phylum per Site
#graph_site <- aggregate(Abundance ~ group + Phylum, data = graph, FUN = mean, na.rm = TRUE)
graph_site <- graph %>%
  group_by(group) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup()


# Create the bar plot grouped by Site after grouping
spatial_plot_after <- ggplot(graph_site, aes(x = group, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "", x = group, y = "Relative Abundance (%)") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 15),
    axis.text = element_text(size = 15, face = "bold", color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, face = "bold", color = "black"),
    axis.title = element_text(size = 15, face = "bold", color = "black"),
    legend.text = element_text(size = 13, face = "bold", color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black")
  ) +
  guides(fill = guide_legend(ncol = 1)) +
  ggplot2::theme(axis.text.x = element_text(angle = 45 , hjust = 1.0, vjust = 1, face = "bold", color = "black",size=12)) +
  scale_fill_manual(values = dynamic_palette) + ylim(0, 1)   # Apply dynamic palette
spatial_plot_after
# Save the plot after grouping

# Define the filename (without extension)
file_name <- paste0(alppath,"/taxonomy_", group,"_",method)
# Save the bar plot as a JPEG
ggsave(paste0(file_name, ".jpeg"), plot = spatial_plot_after, width = 10, height = 6)

# Save the ggplot object as an RDS file
saveRDS(spatial_plot_after, paste0(file_name, ".rds"))
#*---------------------------------------------------------------------------


