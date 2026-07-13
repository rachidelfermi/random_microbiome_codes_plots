library(ggplot2)
library(patchwork)

# Set working directory
path <- "/home/bio/Genomics/dada2_github/prof_hirich_asari/hafta16sRESULTS/hafsa_roots/results/cor_env_heapmap_boplot"
setwd(path)

# List all .rds files
heatmap_rds_files <- list.files(pattern = "ggheatmap\\.rds$", full.names = TRUE)

# Extract plant names
plant_names <- gsub("^2|ggheatmap\\.rds$", "", basename(heatmap_rds_files))
plant_names <- gsub("_", " ", plant_names)

# Load and label plots
heatmap_plot_list <- mapply(function(file, plant_name) {
  obj <- readRDS(file)
  
  # If it's a list, extract the first ggplot
  if (is.list(obj) && inherits(obj[[1]], "gg")) {
    p <- obj[[1]]
    return(
      p + labs(title = plant_name) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
    )
  }
  
  # If it's directly a ggplot
  if (inherits(obj, "gg")) {
    return(
      obj + labs(title = plant_name) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
    )
  }
  
  warning("Unrecognized plot type in file: ", file)
  return(NULL)
}, heatmap_rds_files, plant_names, SIMPLIFY = FALSE)

# Remove NULLs
heatmap_plot_list <- Filter(Negate(is.null), heatmap_plot_list)

# Combine and save
if (length(heatmap_plot_list) > 0) {
  combined_plot <- wrap_plots(heatmap_plot_list, ncol = 2) +
    plot_annotation(tag_levels = "A", title = "")
  
  ggsave("combined_ggheatmap_vertical.png", combined_plot, width = 16, height = 12, dpi = 300)
} else {
  message("No valid plots to combine.")
}
