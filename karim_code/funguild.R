#!/usr/bin/env Rscript

# ===========================
# FUNGuild per Species
# grouped by sample_type
# keep replicates > 1
# ===========================

suppressPackageStartupMessages({
  library(ggplot2)
  library(tidyr)
  library(phyloseq)
  library(dplyr)
  library(fs)
  library(vegan)
  library(microeco)
  library(tibble)
})

#---------------------- Paths ----------------------#
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisia microbiome analysis_ITS"
outpath <- file.path(path, "result_and_plot", "funguild_by_species")
dir_create(outpath)
setwd(path)

#---------------------- Load data ----------------------#
ps <- readRDS("phyloseq_ITS.rds")

#---------------------- Clean ----------------------#
ps <- prune_samples(sample_sums(ps) > 0, ps)
meta <- data.frame(sample_data(ps))

#---------------------- Keep valid groups ----------------------#
valid_groups <- meta %>%
  group_by(species, sample_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

print(valid_groups)

#---------------------- Loop per SPECIES ----------------------#
species_list <- unique(valid_groups$species)

for(sp in species_list){
  
  cat("\n========================\n")
  cat("Processing species:", sp, "\n")
  
  sp_clean <- gsub(" ", "_", sp)
  sp_dir <- file.path(outpath, sp_clean)
  dir_create(sp_dir)
  
  # subset species
  ps_sp <- subset_samples(ps, species == sp)
  ps_sp <- prune_samples(sample_sums(ps_sp) > 0, ps_sp)
  
  # keep only valid sample_types
  valid_st <- valid_groups %>%
    filter(species == sp) %>%
    pull(sample_type)
  
  ps_sp <- subset_samples(ps_sp, sample_type %in% valid_st)
  
  if(nsamples(ps_sp) < 2){
    cat("Skipping species (not enough samples)\n")
    next
  }
  
  ps_sp <- prune_taxa(taxa_sums(ps_sp) > 100, ps_sp)
  
  #---------------------- Prepare ----------------------#
  otu <- vegan_otu(ps_sp) %>% t() %>% as.data.frame()
  tax <- vegan_tax(ps_sp) %>% as.data.frame()
  
  dataset <- microtable$new(
    sample_table = sample_data(ps_sp),
    otu_table = otu,
    tax_table = tax
  )
  
  #---------------------- FUNGuild ----------------------#
  t2 <- trans_func$new(dataset)
  t2$cal_spe_func()
  funguild_data <- t2$res_spe_func_raw_funguild
  
  write.csv(funguild_data,
            file.path(sp_dir, paste0("funguild_", sp_clean, ".csv")),
            row.names = FALSE)
  
  #---------------------- Merge abundance ----------------------#
  otu_df <- as.data.frame(otu_table(ps_sp)) %>%
    rownames_to_column("ASV")
  
  funguild_data$ASV <- rownames(funguild_data)
  
  funguild_abund <- left_join(funguild_data, otu_df, by = "ASV")
  
  funguild_long <- funguild_abund %>%
    pivot_longer(
      cols = all_of(sample_names(ps_sp)),
      names_to = "Sample",
      values_to = "Abundance"
    ) %>%
    filter(!is.na(trophicMode)) %>%
    mutate(Abundance = as.numeric(Abundance))
  
  #---------------------- Metadata ----------------------#
  meta_sp <- rownames_to_column(
    data.frame(sample_data(ps_sp)), var = "Sample"
  )
  
  funguild_long <- left_join(funguild_long, meta_sp, by = "Sample")
  
  #---------------------- Relative abundance ----------------------#
  trophic_summary <- funguild_long %>%
    group_by(sample_type, Sample, trophicMode) %>%
    summarise(TotalAbundance = sum(Abundance), .groups = "drop") %>%
    group_by(Sample) %>%
    mutate(RelAbundance = TotalAbundance / sum(TotalAbundance) * 100)
  
  trophic_summary$trophicMode[trophic_summary$trophicMode == ""] <- "Unassigned"
  
  #---------------------- STAT TABLE (mean per sample_type) ----------------------#
  trophic_stats <- trophic_summary %>%
    group_by(sample_type, trophicMode) %>%
    summarise(
      Mean = mean(RelAbundance),
      SD = sd(RelAbundance),
      N = n(),
      .groups = "drop"
    )
  
  write.csv(trophic_stats,
            file.path(sp_dir, paste0("trophic_stats_", sp_clean, ".csv")),
            row.names = FALSE)
  
  #---------------------- PLOT (grouped by sample_type) ----------------------#
  #---------------------- PLOT (NO error bars, clean) ----------------------#
  p <- ggplot(trophic_stats,
              aes(x = sample_type, y = Mean, fill = trophicMode)) +
    geom_bar(stat = "identity") +
    theme_minimal(base_size = 14) +
    labs(title = sp,
         y = "Relative Abundance (%)",
         x = "Sample Type") +
    scale_fill_brewer(palette = "Paired") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # save
  ggsave(file.path(sp_dir, paste0("barplot_", sp_clean, ".pdf")),
         p, width = 7, height = 5)
  
  ggsave(file.path(sp_dir, paste0("barplot_", sp_clean, ".jpeg")),
         p, width = 7, height = 5)
  # save BOTH formats

  
}

cat("\n=== DONE ===\n")