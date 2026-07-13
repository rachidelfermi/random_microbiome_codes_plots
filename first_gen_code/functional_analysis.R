# --- Load required libraries ---
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/runRefBlast2.R")

library(EasyStat)
library(ggplot2)
library(WGCNA)
library(tidyverse)
library(ggtree)
library(microeco)
library(ggClusterNet)
library(phyloseq)
library(magrittr)
library(fs)

# --- Define paths ---
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
funcpath <- file.path(path, "result_and_plot", "Tax4Fun2")
fugipath <- file.path(funcpath, "funguild")
dir_create(funcpath)
dir_create(fugipath)
setwd(path)

# --- Load Phyloseq object ---
ps <- readRDS("phyloseq_obj_its.rds")
head(sample_data(ps))
plant="Wheat"
ps <- subset_samples(ps, Plant == plant)
#ps <- subset_taxa(ps, !is.na(Kingdom) & Kingdom == "Fungi")
ps <- prune_taxa(taxa_sums(ps) > 100, ps)
# --- Extract OTU and taxonomy tables ---
otu <- vegan_otu(ps) %>% t() %>% as.data.frame()
tax <- vegan_tax(ps) %>% as.data.frame()

# --- Build microeco object and keep only fungi ---
dataset <- microtable$new(sample_table = sample_data(ps), otu_table = otu, tax_table = tax)


# --- Functional prediction using FUNGuild ---
t2 <- trans_func$new(dataset)
t2$cal_spe_func()
funguild_data <- t2$res_spe_func_raw_funguild

# --- Save raw FUNGuild results ---
write.csv(funguild_data, file.path(fugipath, "funguild_Wheat.csv"))

# --- Merge FUNGuild output with abundance table ---
otu_df <- as.data.frame(otu_table(ps)) %>%
  rownames_to_column("ASV")
funguild_data$ASV <- rownames(funguild_data)
funguild_abund <- left_join(funguild_data, otu_df, by = "ASV")

# ✅ Correct pivot to long format using actual sample names
funguild_long <- funguild_abund %>%
  pivot_longer(
    cols = all_of(sample_names(ps)),  # ✅ FIXED LINE
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  filter(!is.na(trophicMode)) %>%
  mutate(Abundance = as.numeric(Abundance))  # ensure numeric


# --- Merge sample metadata ---

meta <- rownames_to_column(data.frame(sample_data(ps)), var = "Sample")

table(meta$Type)
nsamples(ps)  
otu_table(ps)[1:5, ]  # Look at the column/sample names

funguild_long <- left_join(funguild_long, meta, by = "Sample")

# --- Calculate relative abundance per sample and trophic mode ---
trophic_summary <- funguild_long %>%
  group_by(Sample, trophicMode) %>%
  summarise(TotalAbundance = sum(Abundance), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(RelAbundance = TotalAbundance / sum(TotalAbundance) * 100)

trophic_summary <- trophic_summary %>%
  mutate(trophicMode = ifelse(trophicMode == "", "Unassigned", trophicMode))

# --- Save summary table ---
write.csv(trophic_summary, file.path(fugipath, "funguild_trophic_relative_abundance_Wheat.csv"), row.names = FALSE)

# --- Plot 1: Relative abundance per trophic mode across samples ---
p1 <- ggplot(trophic_summary, aes(x = Sample, y = RelAbundance, fill = trophicMode)) +
  geom_bar(stat = "identity") +
  theme_minimal(base_size = 14) +
  labs(title = "Trophic Mode Composition",
       y = "Relative Abundance (%)", x = "Sample") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_brewer(palette = "Paired")

ggsave(file.path(fugipath, "funguild_barplot_per_sample_Wheat.pdf"), p1, width = 10, height = 6)
ggsave(file.path(fugipath, "funguild_barplot_per_sample_Wheat.jpeg"), p1, width = 10, height = 6)
# --- Plot 2: Grouped by metadata column (e.g., Site or Treatment) ---
# 📝 Replace 'Site' with your metadata column of interest (e.g., Treatment, Location, etc.)
if ("Type" %in% colnames(funguild_long)) {
  trophic_grouped <- funguild_long %>%
    group_by(Type, trophicMode) %>%
    summarise(TotalAbundance = sum(Abundance), .groups = "drop") %>%
    group_by(Type) %>%
    mutate(RelAbundance = TotalAbundance / sum(TotalAbundance) * 100)
  trophic_grouped <- trophic_grouped %>%
    mutate(trophicMode = ifelse(trophicMode == "", "Unassigned", trophicMode))
  p2 <- ggplot(trophic_grouped, aes(x = Type, y = RelAbundance, fill = trophicMode)) +
    geom_bar(stat = "identity", position = "stack") +
    theme_minimal(base_size = 14) +
    labs(title = "Trophic Mode Composition",
         y = "Relative Abundance (%)", x = "Type") +
    scale_fill_brewer(palette = "Paired") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(fugipath, "funguild_barplot_by_Wheat.pdf"), p2, width = 8, height = 6)
  ggsave(file.path(fugipath, "funguild_barplot_by_Wheat.jpeg"), p2, width = 8, height = 6)
}

# --- Optional: Filter by high-confidence predictions only ---
funguild_high <- funguild_data %>% filter(confidenceRanking %in% c("Probable", "Highly Probable"))
write.csv(funguild_high, file.path(fugipath, "funguild_high_confidence_Wheat.csv"))
