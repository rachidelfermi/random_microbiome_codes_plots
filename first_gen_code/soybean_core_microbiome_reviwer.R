## =========================================
## Figure 6 – ITS core microbiome (per Type)
## Genus-level, ≥80% prevalence
## Export per-Type CSV (0–1 normalized)
## =========================================

# -------------------------------
# Libraries
# -------------------------------
library(phyloseq)
library(dplyr)
library(ggplot2)
library(viridis)
library(fs)

# -------------------------------
# Paths
# -------------------------------
path <- "/home/bio/Genomics/dada2_github/bulbul/results/new_its"
setwd(path)
list.files()
output_dir <- file.path(path, "result_and_plot", "Figure6_core_perType")
dir_create(output_dir)

# -------------------------------
# Load phyloseq object (ITS)
# -------------------------------
ps <- readRDS("physeq_obj_ITS.rds")

# -------------------------------
# Transform to relative abundance (0–1)
# -------------------------------
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))

# -------------------------------
# Agglomerate at Genus level
# -------------------------------
ps_genus <- tax_glom(ps_rel, taxrank = "Genus")

# Fix missing Genus names
tax_table(ps_genus)[, "Genus"] <- as.character(tax_table(ps_genus)[, "Genus"])
tax_table(ps_genus)[is.na(tax_table(ps_genus)[, "Genus"]), "Genus"] <- "Unclassified"

# -------------------------------
# Split by Type FIRST
# -------------------------------
ps_root  <- subset_samples(ps_genus, Type == "Root")
ps_rhizo <- subset_samples(ps_genus, Type == "Rhizosphere")

# -------------------------------
# Function: core microbiome per Type
# -------------------------------
get_core_per_type <- function(ps_obj, type_name) {
  
  df <- psmelt(ps_obj)
  
  # Core definition (≥80% prevalence)
  core_table <- df %>%
    filter(Abundance > 0) %>%
    group_by(Genus) %>%
    summarise(
      n_present  = n_distinct(Sample),
      n_total    = n_distinct(df$Sample),
      Prevalence = n_present / n_total,
      .groups = "drop"
    ) %>%
    filter(Prevalence >= 0.8)
  
  # Keep only core genera
  core_df <- df %>%
    inner_join(core_table, by = "Genus") %>%
    mutate(Type = type_name)
  
  return(core_df)
}

# -------------------------------
# Compute core per Type
# -------------------------------
core_root_df  <- get_core_per_type(ps_root,  "Root")
core_rhizo_df <- get_core_per_type(ps_rhizo, "Rhizosphere")

# -------------------------------
# Enforce normalization (0–1 per sample)
# -------------------------------
core_root_df <- core_root_df %>%
  group_by(Sample) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

core_rhizo_df <- core_rhizo_df %>%
  group_by(Sample) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup()

# -------------------------------
# SAVE CSVs (PER TYPE)
# -------------------------------
write.csv(
  core_root_df %>%
    select(Sample, Type, Genus, Abundance, Prevalence),
  file.path(output_dir, "core_Root_by_sample.csv"),
  row.names = FALSE
)

write.csv(
  core_rhizo_df %>%
    select(Sample, Type, Genus, Abundance, Prevalence),
  file.path(output_dir, "core_Rhizosphere_by_sample.csv"),
  row.names = FALSE
)

# -------------------------------
# Combine for plotting
# -------------------------------
ps_core_df <- bind_rows(core_root_df, core_rhizo_df)

# -------------------------------
# Plot – Core ITS by sample
# -------------------------------
fig6_its <- ggplot(ps_core_df,
                   aes(x = Sample, y = Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ Type, scales = "free_x") +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_fill_viridis_d(option = "turbo") +
  theme_bw() +
  theme(
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text.x  = element_text(
      angle = 90, vjust = 0.5, hjust = 1,
      face = "bold", size = 9
    ),
    axis.text.y  = element_text(face = "bold", size = 12),
    axis.ticks.x = element_blank(),
    strip.text   = element_text(face = "bold", size = 13),
    legend.title = element_text(face = "bold", size = 13),
    legend.text  = element_text(size = 11),
    legend.position = "right"
  ) +
  guides(fill = guide_legend(ncol = 2)) +
  ylab("Relative abundance") +
  xlab("Sample") 

fig6_its

# -------------------------------
# Save plot
# -------------------------------
ggsave(
  file.path(output_dir, "Figure6_core_perType_by_sample.jpeg"),
  fig6_its, width = 12, height = 7, dpi = 300
)

ggsave(
  file.path(output_dir, "Figure6_core_perType_by_sample.svg"),
  fig6_its, width = 12, height = 7
)

saveRDS(
  fig6_its,
  file.path(output_dir, "Figure6__core_perType_by_sample.rds")
)

