library(openxlsx)
library(ggplot2)
library(dplyr)


# Check for NA in Phylum

# Set path and load Excel data
path<-"/home/bio/Genomics/dada2_github/prof_hirich_asari/anas_its_results/Anas_ITS/results" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()

df <- read.xlsx("./result_and_plot/core_output/m__indicator_asvs.xlsx", sheet = 1)

# Format Genus as factor
df$Family <- as.factor(df$Family)

# Define plot filename
plot_name <- "all_indicator_genus"
df$Sample_type <- tools::toTitleCase(df$Sample_type)
# Create plot
p <- ggplot(df, aes(x = Mean_Abundance, y = Family)) +
  geom_point(aes(size = Mean_Abundance, color = Sample_type), alpha = 0.7) +
  scale_size_continuous(range = c(3, 10)) +
  scale_color_manual(values = c(
    "S1" = "#e83b3b",
    "S2" = "#0080ff",
    "S3" = "#3cb44b",
    "S4" = "#ffe119"
  )) +
  theme_minimal() +
  labs(
    title = "",
    x = "Mean Abundance",
    y = "Family",
    size = "Mean Abundance",
    color = "Sample Type"
  ) +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"),       # Bold genus labels
    axis.text.x = element_text(size = 12),                      # X-axis ticks
    axis.title = element_text(size = 11, face = "bold"),        # Axis titles
    legend.title = element_text(size = 12, face = "bold"),      # Legend titles (size & color)
    legend.text = element_text(size = 11, face = "bold")                       # Legend entries
  )
p
# Save as JPEG
ggsave(
  filename = paste0(plot_name, ".jpeg"),
  plot = p,
  width = 10,
  height = 6,
  dpi = 300,
  units = "in"
)
rank_names(ps)
# Save as TIFF
ggsave(
  filename = paste0(plot_name, ".tiff"),
  plot = p,
  width = 10,
  height = 6,
  dpi = 300,
  units = "in"
)
