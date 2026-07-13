library(ggplot2)
library(patchwork)

# Set working directory
path <- "/home/bio/Genomics/dada2_github/prof_hirich_asari/hafta16sRESULTS/hafsa_roots/results/cor_env_heapmap_boplot"
setwd(path)

# List all ggheatmap RDS files
heatmap_rds_files <- list.files(pattern = "ggheatmap\\.rds$")

# Extract plant names (cleaned for title use)
plant_names <- gsub("^2|ggheatmap\\.rds$", "", heatmap_rds_files)
plant_names <- gsub("_", " ", plant_names)  # Optional: replace underscores with spaces
p <- readRDS("2Lavandula_coronopifoliaggheatmap.rds")
class(p)
# Load and label plots
make_heatmap_plot <- function(rds_file, plant_name) {
  p <- readRDS(rds_file)
  p +
    labs(title = plant_name) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
    )
}

# Build plot list
heatmap_plot_list <- mapply(make_heatmap_plot, heatmap_rds_files, plant_names, SIMPLIFY = FALSE)

# Remove any NULLs or errors
heatmap_plot_list <- Filter(Negate(is.null), heatmap_plot_list)

# Combine plots
if (length(heatmap_plot_list) > 0) {
  combined_plot <- wrap_plots(heatmap_plot_list, ncol = 2) + plot_annotation(tag_levels = 'A')
  combined_horizontal <- wrap_plots(heatmap_plot_list, ncol = length(heatmap_plot_list)) + plot_annotation(tag_levels = 'A')
  
  # Save
  ggsave("combined_ggheatmap_vertical.png", combined_plot, width = 14, height = 10, dpi = 300)
  ggsave("combined_ggheatmap_horizontal.png", combined_horizontal, width = 7 * length(heatmap_plot_list), height = 7, dpi = 300)
} else {
  message("No heatmap plots found.")
}
