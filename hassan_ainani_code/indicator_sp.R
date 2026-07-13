#!/usr/bin/env Rscript

# ==========================================================
# Core microbiome + Indicator species + Bubble plots
# - Within each Country (PD vs Control)
# - Across all Countries (PD vs Control)
# ==========================================================

suppressPackageStartupMessages({
  library(fs)
  library(openxlsx)
  library(phyloseq)
  library(microbiome)
  library(indicspecies)
  library(tidyverse)
  library(dplyr)
  library(readr)
})

# ---------------------- User Parameters ---------------------- #
path <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
ps_file <- "physeq_obj_PRK.rds"
tax_level <- "Genus"  # can change to Family, Species, etc.

setwd(path)
ps <- readRDS(ps_file)

# ---------------------- Filtering ---------------------- #
ps <- prune_samples(sample_sums(ps) > 200, ps)
ps <- subset_samples(ps, Origin == "Gut")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

# ---------------------- Output directories ---------------------- #
core_base_dir <- file.path(path, "result_and_plot", "core_output")
ind_base_dir  <- file.path(path, "result_and_plot", "indicator_output")
fs::dir_create(core_base_dir)
fs::dir_create(ind_base_dir)

# ---------------------- Helper: Indicator species ---------------------- #
# ---------------------- Helper: Indicator species ---------------------- #
run_indicator <- function(ps_in, group_col, out_prefix, p_cutoff = 0.05) {
  outdir <- file.path(ind_base_dir, out_prefix)
  fs::dir_create(outdir)
  
  asv_table <- t(otu_table(ps_in))
  meta <- as(sample_data(ps_in), "data.frame")
  groups <- meta[[group_col]]
  
  if (length(unique(groups)) < 2) {
    message(out_prefix, ": skipping — fewer than 2 groups in ", group_col)
    return(invisible(NULL))
  }
  
  set.seed(123)
  indval_result <- multipatt(asv_table, groups, func = "IndVal.g", duleg = TRUE, control = how(nperm = 999))
  summary_res <- summary(indval_result, indvalcomp = TRUE)
  sink(file.path(outdir, "indicator_summary.txt")); print(summary_res); sink()
  
  indicator_df <- as.data.frame(indval_result$sign)
  indicator_df$ASV <- rownames(indicator_df)
  
  # Keep significant (p <= p_cutoff)
  indicator_df <- indicator_df[indicator_df$p.value <= p_cutoff, , drop = FALSE]
  if (nrow(indicator_df) == 0) {
    write.csv(indicator_df, file.path(outdir, "indicator_ASVs_significant_NONE.csv"), row.names = FALSE)
    return(invisible(NULL))
  }
  
  # Attach taxonomy
  tax_df <- as.data.frame(tax_table(ps_in))
  tax_df$ASV <- rownames(tax_df)
  indicator_df <- left_join(indicator_df, tax_df, by = "ASV")
  
  # Mean abundance across samples (%)
  indicator_df$Mean_Abundance <- colMeans(asv_table)[indicator_df$ASV] * 100
  
  # 🔹 Map numeric index → actual group label (this restores the 'Group' column)
  idx_levels <- levels(factor(groups))
  indicator_df$Group <- NA_character_
  if ("index" %in% names(indicator_df) && !is.null(idx_levels)) {
    idx_map <- setNames(idx_levels[seq_along(idx_levels)], seq_along(idx_levels))
    indicator_df$Group <- unname(idx_map[as.character(indicator_df$index)])
  }
  
  # Drop any all-NA rows that sometimes appear
  indicator_df <- indicator_df %>%
    dplyr::filter(!dplyr::if_all(dplyr::everything(), ~ is.na(.)))
  
  # Save results
  write.csv(indicator_df, file.path(outdir, "indicator_ASVs_significant.csv"), row.names = FALSE)
  saveRDS(indicator_df, file.path(outdir, "indicator_table_significant.rds"))
  saveRDS(indval_result, file.path(outdir, "multipatt_result.rds"))
  
  message("Indicator species saved in: ", outdir)
  invisible(NULL)
}

# ---------------------- Helper: Core microbiome ---------------------- #
run_core <- function(ps_in, group_col, out_prefix, detection = 0.001, prevalence = 0.5) {
  outdir <- file.path(core_base_dir, out_prefix)
  fs::dir_create(outdir)
  
  ps_comp <- microbiome::transform(ps_in, "compositional")
  meta <- as(sample_data(ps_comp), "data.frame")
  groups <- factor(meta[[group_col]])
  
  core_lists <- list()
  for (lev in levels(groups)) {
    keep_ids <- rownames(meta)[groups == lev]
    ps_g <- prune_samples(keep_ids, ps_comp)
    cm <- microbiome::core_members(ps_g, detection = detection, prevalence = prevalence)
    core_lists[[lev]] <- cm
    write.csv(data.frame(Taxon = cm),
              file.path(outdir, paste0("core_members_", group_col, "_", lev, ".csv")),
              row.names = FALSE)
  }
  
  all_union <- sort(unique(unlist(core_lists)))
  all_intersection <- if (length(core_lists)) Reduce(intersect, core_lists) else character(0)
  
  write.csv(data.frame(Taxon = all_union), file.path(outdir, paste0("core_union_", group_col, ".csv")), row.names = FALSE)
  write.csv(data.frame(Taxon = all_intersection), file.path(outdir, paste0("core_intersection_", group_col, ".csv")), row.names = FALSE)
  saveRDS(core_lists, file.path(outdir, paste0("core_lists_", group_col, ".rds")))
  
  message("Core microbiome saved in: ", outdir)
}

# ---------------------- Helper: Bubble plot ---------------------- #
plot_indicator_bubbles <- function(in_csv, out_base, title_text) {
  if (!file.exists(in_csv)) {
    message("No CSV found at ", in_csv)
    return(invisible(NULL))
  }
  
  df <- read_csv(in_csv, show_col_types = FALSE)
  
  # Safeguard: choose the best available taxonomic level
  if (!"Genus" %in% colnames(df)) {
    if ("Family" %in% colnames(df)) df$Genus <- df$Family
    else df$Genus <- "Unclassified"
  }
  
  # Add color grouping
  if (!"Group" %in% colnames(df)) {
    df$Group <- "Unknown"
  }
  
  df <- df %>%
    mutate(Category = Group,
           Mean = Mean_Abundance,
           Genus = ifelse(is.na(Genus) | Genus == "", "Unclassified", Genus))
  
  # Order y-axis by mean abundance
  fam_order <- df %>%
    group_by(Genus) %>%
    summarise(Mean_overall = mean(Mean, na.rm = TRUE)) %>%
    arrange(desc(Mean_overall)) %>%
    pull(Genus)
  
  df$Genus <- factor(df$Genus, levels = fam_order)
  
  # Count indicator taxa
  n_taxa <- length(unique(df$Genus))
  message("→ Plotting ", n_taxa, " indicator taxa")
  
  # Define dynamic height (each 2.5 rows = ~0.25 inch)
  plot_height <- max(4, n_taxa * 0.13)
  plot_width <- 10
  
  # Generate the bubble plot
  p <- ggplot(df, aes(x = Mean, y = Genus, color = Category, size = Mean)) +
    geom_point(alpha = 0.8) +
    theme_minimal(base_size = 12) +
    labs(title = title_text,
         x = "Mean Abundance (%)",
         y = "Genus") +
    scale_size_continuous(range = c(3, 10)) +
    theme(
      axis.text.y = element_text(size = 9, face = "bold"),
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 10)
    )
  
  # Save with height adjusted to number of taxa
  ggsave(paste0(out_base, ".jpeg"), p, width = plot_width, height = plot_height, dpi = 300)
  ggsave(paste0(out_base, ".pdf"), p, width = plot_width, height = plot_height, dpi = 300)
  
  invisible(p)
}

# ---------------------- MAIN ANALYSIS ---------------------- #

meta <- as(sample_data(ps), "data.frame")
countries <- sort(unique(meta$Country))

# 1️⃣ Within each Country: PD vs Control
for (ct in countries) {
  message("\n---- Running within-country comparison for ", ct, " ----")
  ps_ct <- subset_samples(ps, Country == ct)
  ps_ct <- prune_taxa(taxa_sums(ps_ct) > 0, ps_ct)
  
  if (length(unique(sample_data(ps_ct)$Condition)) < 2) {
    message("Skipping ", ct, " (only one condition present)")
    next
  }
  
  run_indicator(ps_ct, group_col = "Condition", out_prefix = paste0("Within_", ct, "_Condition"))
  run_core(ps_ct, group_col = "Condition", out_prefix = paste0("Within_", ct, "_Condition"))
  
  csv_path <- file.path(ind_base_dir, paste0("Within_", ct, "_Condition"), "indicator_ASVs_significant.csv")
  plot_indicator_bubbles(csv_path, file.path(ind_base_dir, paste0("Within_", ct, "_Condition"), "bubbles_pd_vs_control"), paste0(ct, " — PD vs Control"))
}

# 2️⃣ Across all countries combined: PD vs Control
message("\n---- Running global PD vs Control ----")
run_indicator(ps, group_col = "Condition", out_prefix = "AllCountries_Condition")
run_core(ps, group_col = "Condition", out_prefix = "AllCountries_Condition")

csv_global <- file.path(ind_base_dir, "AllCountries_Condition", "indicator_ASVs_significant.csv")
plot_indicator_bubbles(csv_global, file.path(ind_base_dir, "AllCountries_Condition", "bubbles_pd_vs_control"), "All Countries — PD vs Control")

message("\n✅ DONE.\nOutputs saved under:\n- Core: ", core_base_dir, "\n- Indicators: ", ind_base_dir, "\n")
