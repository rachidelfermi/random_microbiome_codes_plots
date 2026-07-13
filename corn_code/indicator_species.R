#!/usr/bin/env Rscript

# =========================
# Core microbiome + Indicator species + Bubble plots
# - Between plants (Corn vs Wheat)
# - Within Corn (Root vs Rhizosphere)
# - Within Wheat (Root vs Rhizosphere)
# =========================

suppressPackageStartupMessages({
  # IO / utils
  library(fs)
  library(openxlsx)
  library(tibble)
  library(stringr)
  # Data
  library(phyloseq)
  library(microbiome)
  library(indicspecies)
  library(tidyverse)
  library(dplyr)
  # Plot
  library(ggplot2)
  library(readr)
})

# -------- Paths & input --------
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"  # CHANGE ME if needed
setwd(path)
ps <- base::readRDS("phyloseq_obj_its.rds")

# -------- Light filtering (keeps your style) --------
ps1 <- prune_samples(sample_sums(ps) > 200, ps)

# Keep only taxa with non-empty Phylum
tax <- as.data.frame(phyloseq::tax_table(ps1))
keep_taxa <- !is.na(tax$Phylum) & tax$Phylum != ""
ps1_filtered <- prune_taxa(keep_taxa, ps1)

# Output directories
core_base_dir <- file.path(path, "result_and_plot", "core_output")
ind_base_dir  <- file.path(path, "result_and_plot", "indicator_output")
fs::dir_create(core_base_dir)
fs::dir_create(ind_base_dir)

# -------- Normalize Type labels for consistency --------
sd_all <- sample_data(ps1_filtered)
sd_all$Type <- as.character(sd_all$Type)
sd_all$Type <- trimws(sd_all$Type)
sd_all$Type[sd_all$Type %in% c("Root","Roots","root","roots")] <- "Root"
sd_all$Type[sd_all$Type %in% c("Rhizo","Rhizosphere","rhizo","rhizosphere","Rizo","Rizhosphere")] <- "Rhizosphere"
sd_all$Type <- factor(sd_all$Type, levels = c("Root","Rhizosphere"))
sample_data(ps1_filtered) <- sd_all

# =========================
# Helper: INDICATOR SPECIES (IndVal)
# =========================
run_indicator <- function(ps_in, group_col, out_dir_prefix, p_cutoff = 0.05) {
  outdir <- file.path(ind_base_dir, out_dir_prefix)
  fs::dir_create(outdir)
  
  asv_table <- t(otu_table(ps_in))             # samples x ASV
  meta <- as(sample_data(ps_in), "data.frame")
  
  if (!group_col %in% colnames(meta)) {
    stop(paste0("Grouping column '", group_col, "' not found in sample_data."))
  }
  
  groups <- meta[[group_col]]
  cat("Sample counts per ", group_col, ":\n", sep = "")
  print(table(groups))
  
  if (length(unique(groups)) < 2) {
    warning(out_dir_prefix, ": fewer than 2 levels in ", group_col, " — skipping indicator analysis.")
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
    message("No significant indicators for ", out_dir_prefix, " at p <=", p_cutoff)
    return(invisible(NULL))
  }
  
  # Mean abundance across all samples (%)
  mean_abund <- colMeans(asv_table) * 100
  indicator_df$Mean_Abundance <- mean_abund[indicator_df$ASV]
  
  # Attach taxonomy
  tax_df <- as.data.frame(as(phyloseq::tax_table(ps_in), "matrix"))
  tax_df$ASV <- rownames(tax_df)
  indicator_df <- dplyr::left_join(indicator_df, tax_df, by = "ASV")
  
  # Map index -> group label (only relevant when using Group schema)
  idx_levels <- levels(factor(groups))
  indicator_df$Group <- NA_character_
  if ("index" %in% names(indicator_df) && !is.null(idx_levels)) {
    idx_map <- setNames(idx_levels[seq_along(idx_levels)], seq_along(idx_levels))
    indicator_df$Group <- unname(idx_map[as.character(indicator_df$index)])
  }
  # Drop rows that are entirely NA (s.xxx columns can create blank rows)
  indicator_df <- indicator_df %>%
    dplyr::filter(!dplyr::if_all(dplyr::everything(), ~ is.na(.)))
  
  # Save tables
  write.csv(indicator_df, file.path(outdir, "indicator_ASVs_significant.csv"), row.names = FALSE)
  wb <- createWorkbook(); addWorksheet(wb, "indicator_ASVs"); writeData(wb, "indicator_ASVs", indicator_df)
  saveWorkbook(wb, file.path(outdir, "indicator_ASVs_significant.xlsx"), overwrite = TRUE)
  
  # Save R objects
  saveRDS(indval_result, file.path(outdir, "multipatt_result.rds"))
  saveRDS(indicator_df, file.path(outdir, "indicator_table_significant.rds"))
  
  message("Indicator species saved in: ", outdir)
  invisible(NULL)
}

# =========================
# Helper: CORE MICROBIOME
# =========================
run_core <- function(ps_in, group_col, out_dir_prefix,
                     detection = 0.001, prevalence = 0.5) {
  outdir <- file.path(core_base_dir, out_dir_prefix)
  fs::dir_create(outdir)
  
  if (!group_col %in% colnames(sample_data(ps_in))) {
    stop(paste0("Grouping column '", group_col, "' not found in sample_data."))
  }
  
  ps_comp <- microbiome::transform(ps_in, "compositional")
  md <- as(sample_data(ps_comp), "data.frame")
  groups <- factor(md[[group_col]])
  lvls <- levels(groups)
  
  core_lists <- list()
  for (lev in lvls) {
    keep_ids <- rownames(md)[groups == lev]
    if (length(keep_ids) == 0) next
    ps_g <- prune_samples(keep_ids, ps_comp)
    cm <- microbiome::core_members(ps_g, detection = detection, prevalence = prevalence)
    core_lists[[lev]] <- cm
    write.csv(data.frame(Taxon = cm), file.path(outdir, paste0("core_members_", group_col, "_", lev, ".csv")), row.names = FALSE)
  }
  
  all_union <- sort(unique(unlist(core_lists)))
  all_intersection <- if (length(core_lists)) Reduce(intersect, core_lists) else character(0)
  write.csv(data.frame(Taxon = all_union),        file.path(outdir, paste0("core_members_union_", group_col, ".csv")), row.names = FALSE)
  write.csv(data.frame(Taxon = all_intersection), file.path(outdir, paste0("core_members_intersection_", group_col, ".csv")), row.names = FALSE)
  
  if (length(all_union) > 0) {
    presence <- do.call(cbind, lapply(lvls, function(lev) as.integer(all_union %in% core_lists[[lev]])))
    colnames(presence) <- lvls
    presence_df <- data.frame(Taxon = all_union, presence, check.names = FALSE)
    write.csv(presence_df, file.path(outdir, paste0("core_presence_matrix_", group_col, ".csv")), row.names = FALSE)
  }
  
  saveRDS(core_lists, file.path(outdir, paste0("core_lists_", group_col, ".rds")))
  message("Core microbiome saved in: ", outdir,
          " (detection=", detection, ", prevalence=", prevalence, ")")
  invisible(NULL)
}

# =========================
# Bubble plot helpers (CSV)
# - Plants (Corn vs Wheat): expects Enriched + MeanAbundanceFrac
# - Type   (Root vs Rhizo): expects Group + Mean_Abundance
# =========================

# Normalize either schema to (Family, Category, Mean, Dataset)
.normalize_indicator_df <- function(df_raw) {
  names(df_raw) <- names(df_raw) |>
    str_replace_all("\\s+", "_") |>
    str_replace_all("\\.+", "_") |>
    str_trim()
  
  df <- df_raw
  
  # Ensure y-axis
  if (!"Family" %in% names(df)) {
    if ("Genus" %in% names(df)) {
      df$Family <- df$Genus
      warning("No 'Family' column found. Using 'Genus' for y-axis.")
    } else {
      stop("Neither 'Family' nor 'Genus' found. Cannot plot.")
    }
  }
  
  if (all(c("Enriched","MeanAbundanceFrac") %in% names(df))) {
    df <- df %>%
      mutate(
        Category = tools::toTitleCase(as.character(Enriched)),
        Mean     = as.numeric(MeanAbundanceFrac),
        Dataset  = "Corn vs Wheat"
      )
  } else if (all(c("Group","Mean_Abundance") %in% names(df))) {
    df <- df %>%
      mutate(
        Category = tools::toTitleCase(as.character(Group)),
        Mean     = as.numeric(Mean_Abundance),
        Dataset  = "Root vs Rhizosphere"
      )
  } else {
    stop("Unrecognized indicator schema. Need (Enriched, MeanAbundanceFrac) or (Group, Mean_Abundance).")
  }
  
  df <- df %>%
    mutate(Family = ifelse(is.na(Family) | trimws(Family)=="" , "Unclassified", Family))
  
  fam_order <- df %>%
    group_by(Family) %>%
    summarise(Mean_overall = mean(Mean, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(Mean_overall)) %>%
    pull(Family)
  
  df$Family   <- factor(df$Family, levels = fam_order)
  df$Category <- factor(df$Category)
  df
}

# Fixed palettes
.get_palette <- function(categories) {
  cats <- unique(as.character(categories))
  pal_fixed <- c(
    "Corn" = "#91bfdb",   # sky blue
    "Wheat" = "#fdae61",  # wheat orange
    "Root" = "#7570b3",   # green
    "Rhizosphere" = "#e7298a"  # red
  )
  known <- intersect(names(pal_fixed), cats)
  pal <- pal_fixed[known]
  extras_needed <- setdiff(cats, names(pal))
  if (length(extras_needed) > 0) {
    extras_cols <- grDevices::rainbow(length(extras_needed))
    names(extras_cols) <- extras_needed
    pal <- c(pal, extras_cols)
  }
  pal
}

plot_indicator_bubbles_from_csv <- function(in_csv, out_base, title_override = NULL) {
  stopifnot(file.exists(in_csv))
  df_raw <- readr::read_csv(in_csv, show_col_types = FALSE)
  
  df     <- .normalize_indicator_df(df_raw)
  pal    <- .get_palette(df$Category)
  
  ttl <- if (is.null(title_override)) {
    if (length(unique(df$Dataset)) == 1) unique(df$Dataset) else "Indicator Families"
  } else title_override
  
  p <- ggplot(df, aes(x = Mean, y = Family)) +
    geom_point(aes(size = Mean, color = Category), alpha = 0.75) +
    scale_size_continuous(range = c(3, 10)) +
    scale_color_manual(values = pal) +
    theme_minimal(base_size = 12) +
    labs(
      title = ttl,
      x = "Mean Abundance (fraction or %)",
      y = "Family",
      size = "Mean Abundance",
      color = "Category"
    ) +
    theme(
      axis.text.y   = element_text(size = 10, face = "bold"),
      axis.text.x   = element_text(size = 11),
      axis.title    = element_text(size = 12, face = "bold"),
      legend.title  = element_text(size = 12, face = "bold"),
      legend.text   = element_text(size = 11, face = "bold")
    )
  
  print(p)
  ggsave(paste0(out_base, ".jpeg"), p, width = 10, height = 6, dpi = 300, units = "in")
  ggsave(paste0(out_base, ".pdf"),  p, width = 10, height = 6, dpi = 300, units = "in")
  invisible(p)
}

# =========================
# RUNS + PLOTS
# =========================

# 1) BETWEEN PLANTS (Corn vs Wheat)
run_indicator(ps1_filtered, group_col = "Plant", out_dir_prefix = "BetweenPlants_Plant")
run_core     (ps1_filtered, group_col = "Plant", out_dir_prefix = "BetweenPlants_Plant",
              detection = 0.001, prevalence = 0.5)

between_dir <- file.path(ind_base_dir, "BetweenPlants_Plant")
between_clean <- file.path(between_dir, "indicator_ASVs_significant_CLEAN.csv")  # your curated CSV (Enriched + MeanAbundanceFrac)
between_raw   <- file.path(between_dir, "indicator_ASVs_significant.csv")        # fallback (Group + Mean_Abundance)

if (file.exists(between_clean)) {
  plot_indicator_bubbles_from_csv(
    in_csv      = between_clean,
    out_base    = file.path(between_dir, "indicator_bubbles_plants"),
    title_override = "Corn vs Wheat — Indicator Families"
  )
} else if (file.exists(between_raw)) {
  plot_indicator_bubbles_from_csv(
    in_csv      = between_raw,
    out_base    = file.path(between_dir, "indicator_bubbles_plants"),
    title_override = "Corn vs Wheat — Indicator Families"
  )
} else {
  message("BetweenPlants: no CSV found to plot.")
}

# 2) WITHIN CORN (Root vs Rhizosphere)
md_all   <- as(sample_data(ps1_filtered), "data.frame")
corn_ids <- rownames(md_all)[md_all$Plant == "Corn"]
ps_corn  <- prune_samples(corn_ids, ps1_filtered)

if (length(unique(as.character(sample_data(ps_corn)$Type))) >= 2) {
  run_indicator(ps_corn, group_col = "Type", out_dir_prefix = "WithinCorn_Type")
  run_core     (ps_corn, group_col = "Type", out_dir_prefix = "WithinCorn_Type",
                detection = 0.001, prevalence = 0.5)
  
  corn_dir <- file.path(ind_base_dir, "WithinCorn_Type")
  corn_csv <- file.path(corn_dir, "indicator_ASVs_significant.csv")
  if (file.exists(corn_csv)) {
    plot_indicator_bubbles_from_csv(
      in_csv      = corn_csv,  # Group + Mean_Abundance
      out_base    = file.path(corn_dir, "indicator_bubbles_root_rhizo_Corn"),
      title_override = " "
    )
  } else {
    message("WithinCorn: no CSV found to plot.")
  }
} else {
  message("Skipping Within Corn (Type) — fewer than 2 levels in Type.")
}

# 3) WITHIN WHEAT (Root vs Rhizosphere)
wheat_ids <- rownames(md_all)[md_all$Plant == "Wheat"]
ps_wheat  <- prune_samples(wheat_ids, ps1_filtered)

if (length(unique(as.character(sample_data(ps_wheat)$Type))) >= 2) {
  run_indicator(ps_wheat, group_col = "Type", out_dir_prefix = "WithinWheat_Type")
  run_core     (ps_wheat, group_col = "Type", out_dir_prefix = "WithinWheat_Type",
                detection = 0.001, prevalence = 0.5)
  
  wheat_dir <- file.path(ind_base_dir, "WithinWheat_Type")
  wheat_csv <- file.path(wheat_dir, "indicator_ASVs_significant.csv")
  if (file.exists(wheat_csv)) {
    plot_indicator_bubbles_from_csv(
      in_csv      = wheat_csv,  # Group + Mean_Abundance
      out_base    = file.path(wheat_dir, "indicator_bubbles_root_rhizo_Wheat"),
      title_override = "Wheat — Root vs Rhizosphere (Indicator Families)"
    )
  } else {
    message("WithinWheat: no CSV found to plot.")
  }
} else {
  message("Skipping Within Wheat (Type) — fewer than 2 levels in Type.")
}

message("\nDONE. Outputs:\n- Core:   ", core_base_dir, "\n- IndVal: ", ind_base_dir, "\n",
        "- Plots: saved beside each indicator CSV (JPEG + PDF).\n")

# -------------------------
# OPTIONAL: If you want faceted versions (2 panels per Category), add after each plot:
# p_faceted <- p + facet_wrap(~ Category, ncol = 2, scales = "free_x")
# ggsave("<outbase>_faceted.jpeg", p_faceted, width = 12, height = 6, dpi = 300, units = "in")
# ggsave("<outbase>_faceted.pdf",  p_faceted, width = 12, height = 6, dpi = 300, units = "in")
# -------------------------
