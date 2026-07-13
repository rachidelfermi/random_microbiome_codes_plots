library(tidyverse)
library(phyloseq)
library(linkET)

# ------------------ 1. Set working directory ----------------------------
path <- "/home/bio/Genomics/dada2_github/prof_hirich_asari/hafta16sRESULTS/hafsa_roots/results"
setwd(path)
list.files()
# ------------------ 2. Load and prepare environmental data ---------------
env_data <- read.csv("env_metadata.csv", sep = "\t")

# Do NOT remove the "S" from sample IDs here; assume they match the phyloseq object
env_data <- env_data %>%
  column_to_rownames(var = "SampleID")
# Keep only numeric columns for the Mantel test
env_numeric <- env_data %>% select(where(is.numeric))

# ------------------ 3. Load phyloseq object and extract OTU table ---------
#phyloseq_Lavandula_coronopifolia.rds  phyloseq_Nitraria_retusa.rds
#phyloseq_Lycium_intricatum.rds        phyloseq_Searsia_tripartita.rds
ps <- readRDS("not_merger_phyloseq/phyloseq_Searsia_tripartita.rds") 
plant_name <- "Searsia_tripartita" 
# DO NOT modify sample names in the phyloseq object.
# (For example, sample_names(ps) remains unchanged.)

species_data <- as.data.frame(otu_table(ps))
if (taxa_are_rows(ps)) {
  species_data <- t(species_data)
}

# ------------------ 4. Match samples and ensure identical order -----------
# Identify common samples between species_data and env_numeric
common_samples <- intersect(rownames(species_data), rownames(env_numeric))
# Subset to common samples
species_data <- species_data[common_samples, ]
env_numeric   <- env_numeric[common_samples, ]

# For consistent ordering, sort the sample names.
# (If sample names are like "S8", "S9", "S10", lexicographic sort works fine.)
ordered_samples <- sort(common_samples)
species_data <- species_data[ordered_samples, ]
env_numeric   <- env_numeric[ordered_samples, ]

# ------------------ 5. Prepare sample metadata and compute indices -----------
# Extract sample metadata from the phyloseq object (keeping the "S" in sample IDs)
sample_df <- data.frame(sample_data(ps))
# Subset to the common samples and reorder using ordered_samples
sample_df <- sample_df[rownames(sample_df) %in% common_samples, ]
sample_df <- sample_df[ordered_samples, ]

# Create an "Index" column indicating the row order (i.e., the sample order)
sample_df <- sample_df %>% mutate(Index = 1:n())

# Group by Site to see the index range for each site:
indices_by_site <- sample_df %>%
  group_by(Site) %>%
  summarise(Indices = list(Index))
print(indices_by_site)
# Example output (your actual indices may differ):
# A tibble: 4 x 2
#   Site  Indices  
#   <chr> <list>   
# 1 Site1 <int [3]>   # e.g., indices 1:3
# 2 Site2 <int [4]>   # e.g., indices 4:7
# 3 Site3 <int [4]>   # e.g., indices 8:11
# 4 Site4 <int [3]>   # e.g., indices 12:14

# ------------------ 6. Convert data to numeric matrices -------------------
species_matrix <- as.matrix(species_data)
env_matrix     <- as.matrix(env_numeric)
storage.mode(species_matrix) <- "numeric"
storage.mode(env_matrix)     <- "numeric"

# ------------------ 7. Run the Mantel test using spec_select -----------------
# You now know the index ranges for each site from indices_by_site.
# For example, if the printed output tells you:
#   Site1: 1:3, Site2: 4:7, Site3: 8:11, Site4: 12:14,
# then set spec_select accordingly:
sample_names(ps)
spec_select_list <- list(
  Site1 = indices_by_site$Indices[[which(indices_by_site$Site == "Site1")]],
  Site2 = indices_by_site$Indices[[which(indices_by_site$Site == "Site2")]],
  Site3 = indices_by_site$Indices[[which(indices_by_site$Site == "Site3")]],
  Site4 = indices_by_site$Indices[[which(indices_by_site$Site == "Site4")]]
)
spec_select_list

mantel_result <- mantel_test(
  spec = species_matrix,
  env  = env_matrix,
  method = "spearman" ,
  mantel_fun = "mantel" #,spec_select =  list("Searsia tripartita" = 1:nrow(species_matrix))

) %>%
  mutate(
    r_val = r,
    p_val = p,
    r = cut(r, breaks = c(-Inf, 0.2, 0.4, Inf),
            labels = c("< 0.2", "0.2 – 0.4", ">= 0.4")),
    p = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
            labels = c("< 0.01", "0.01 – 0.05", ">= 0.05"))
  ) %>%
  # Now use numeric columns for labels
  mutate(
    label = paste0("r=", signif(r_val, 2), "\np=", signif(p_val, 2))
  )

# ------------------ 8. (Optional) Visualize results -------------------------
cor2 <- correlate(env_numeric)
mantel_result <- mantel_result %>%
  mutate(spec = " ")
p1 <- qcorrplot(cor2,
                grid_col = "grey50",
                grid_size = 0.2,
                type = "upper",
                diag = FALSE) +
  geom_square() +
  scale_fill_gradientn(colours = c("#610214", "#d05646", "#f5f4f4", "#569cc7", "#0b3b71"),
                       limits = c(-1, 1))

p2 <- p1 +
  geom_mark(size = 4,
            only_mark = TRUE,
            sig_level = c(0.05, 0.01, 0.001),
            sig_thres = 0.05,
            colour = "white")

p3 <- p2 +
  geom_couple(data = mantel_result,
              aes(colour = p, size = r),
              curvature = nice_curvature()) +
  scale_size_manual(values = c(0.5, 1.2, 2)) +
  scale_colour_manual(values = c("#d85c01", "#29d300", "#A2A2A288")) +
  guides(
    size = guide_legend(title = "Mantel r", override.aes = list(colour = "grey35"), order = 2),
    color = guide_legend(title = "Mantel p", override.aes = list(size = 3), order = 1),
    fill = guide_colorbar(title = "Spearman r", order = 3)
  )
p3


# Add a custom rotated label (adjust x and y as needed)

# ------------------ 9. Save outputs (PNG and RDS) ---------------------------
# Use paste0 to include the method parameter in the file names
png_file <- paste0("mantel_result_", plant_name, ".png")
rds_file <- paste0("mantel_result_", plant_name, ".rds")

# Save the plot as a PNG
ggsave(filename = png_file, plot = p3, width = 10, height = 8, dpi = 300)

# Save the Mantel result as an RDS file
saveRDS(p3, file = rds_file)
