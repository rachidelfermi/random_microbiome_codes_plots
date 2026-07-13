#!/usr/bin/env Rscript

## ==========================================================
## Alpha diversity (per-Plant)
## Layout inside each Plant: x = Type (Root, Rhizosphere),
##                           fill/dodge = Treatment (T1–T5)
## Stats (optional): 
##   - KW + pairwise Wilcoxon across Treatments within each Type
##   - Wilcoxon Root vs Rhizo per Treatment
## Outputs per Plant: PNG, SVG, and CSV of p-values per metric + full alpha table
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)    # dplyr, tibble, readr, ggplot2, etc.
  library(magrittr)
  library(fs)
  library(phyloseq)
  library(vegan)
  library(ggpubr)       # stat_pvalue_manual
  library(rstatix)      # tests + add_xy_position
})

## ---------------- User Parameters ---------------- ##
# Which plant(s) to process? Use c("Corn","Wheat") or "Corn" or "Wheat"
PLANTS <- c("Corn","Wheat")

# Toggle statistical layers (TRUE/FALSE)
DO_KW_PAIRWISE_WITHIN_TYPE <- TRUE  # KW + pairwise wilcox across Treatments within each Type
DO_TYPE_DIFF_PER_TREAT     <- F  # Wilcoxon Root vs Rhizo per Treatment

# Paths
path    <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
ps_file <- "phyloseq_obj_its.rds"

## ---------------- Setup ---------------- ##
setwd(path)

result_path <- file.path(path, "result_and_plot")
dir_create(result_path)
res1path   <- file.path(result_path, "Base_diversity")
dir_create(res1path)
res1path <- file.path(res1path, "alpha_Corn")
dir_create(res1path)
## Theme
mytheme1 <- theme_bw() + theme(
  panel.background = element_blank(),
  panel.grid       = element_blank(),
  legend.position  = "right",
  legend.title     = element_blank(),
  legend.background= element_blank(),
  legend.key       = element_blank(),
  plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
  axis.title       = element_text(face = "bold", size = 14, colour = "black"),
  axis.text.x      = element_text(face = "bold", size = 11, colour = "black"),
  axis.text.y      = element_text(face = "bold", size = 12, colour = "black")
)

## Colors
type_levels   <- c("Root","Rhizosphere")
treat_levels  <- c("T1","T2","T3","T4","T5")
treat_cols    <- c("T1"="#4E79A7","T2"="#F28E2B","T3"="#E15759","T4"="#76B7B2","T5"="#59A14F")

## Metrics list
metrics <- c("Shannon","Simpson","Inv_Simpson","Pielou_evenness","Heip_evenness",
             "Simpson_evenness","Dominance","BergerParker",
             "Hill_q0","Hill_q1","Hill_q2",
             "Menhinick","Margalef","Goods_coverage",
             "Richness","Chao1","ACE","Faith_PD")

## ---------------- Core helpers ---------------- ##
alpha_from_ps <- function(ps_obj) {
  # counts: rows = samples, cols = taxa
  mat <- as(otu_table(ps_obj), "matrix")
  if (taxa_are_rows(ps_obj)) mat <- t(mat)
  rownames(mat) <- sample_names(ps_obj)
  
  row_sum  <- function(m) rowSums(m, na.rm = TRUE)
  row_maxp <- function(m) apply(m, 1, function(v) if (sum(v)==0) NA_real_ else max(v/sum(v)))
  row_singletons <- function(m) apply(m, 1, function(v) sum(v == 1, na.rm = TRUE))
  
  Shannon      <- vegan::diversity(mat, index = "shannon")
  Simpson      <- vegan::diversity(mat, index = "simpson")
  Inv_Simpson  <- vegan::diversity(mat, index = "invsimpson")
  S            <- vegan::specnumber(mat)
  N            <- row_sum(mat)
  est          <- vegan::estimateR(mat)
  Richness     <- est[1, ]; Chao1 <- est[2, ]; ACE <- est[4, ]
  Pielou_evenness  <- ifelse(S > 1, Shannon / log(S), NA_real_)
  Heip_evenness    <- ifelse(S > 1, (exp(Shannon) - 1) / (S - 1), NA_real_)
  Dominance        <- 1 - Simpson
  BergerParker     <- row_maxp(mat)
  Simpson_evenness <- ifelse(S > 0, Inv_Simpson / S, NA_real_)
  Hill_q0 <- S; Hill_q1 <- exp(Shannon); Hill_q2 <- Inv_Simpson
  Menhinick <- ifelse(N > 0, S / sqrt(N), NA_real_)
  Margalef  <- ifelse(N > 0, (S - 1) / log(N), NA_real_)
  F1 <- row_singletons(mat); Goods_coverage <- ifelse(N > 0, 1 - (F1 / N), NA_real_)
  
  suppressWarnings({
    Fisher_alpha <- tryCatch(vegan::fisher.alpha(mat), error = function(e) rep(NA_real_, nrow(mat)))
  })
  
  Faith_PD <- rep(NA_real_, nrow(mat))
  if (!is.null(phy_tree(ps_obj, errorIfNULL = FALSE))) {
    tr <- phy_tree(ps_obj)
    if (!is.null(tr$edge.length) && requireNamespace("picante", quietly = TRUE)) {
      comm <- mat; keep <- rowSums(comm) > 0
      PDres <- picante::pd(comm[keep, , drop = FALSE], tr, include.root = TRUE)
      Faith_PD[keep] <- PDres$PD
    } else {
      message("Skipping Faith's PD (no edge lengths or 'picante' not installed).")
    }
  }
  
  report <- data.frame(
    SampleID = rownames(mat),
    Shannon, Simpson, Inv_Simpson,
    Pielou_evenness, Heip_evenness, Simpson_evenness,
    Dominance, BergerParker,
    Hill_q0, Hill_q1, Hill_q2,
    Menhinick, Margalef, Goods_coverage,
    Richness, Chao1, ACE, Faith_PD,
    check.names = TRUE
  )
  return(report)
}

plot_metric_type_treat <- function(df, metric, outdir, plant_name) {
  if (!metric %in% names(df)) return(invisible(NULL))
  dat <- df %>%
    dplyr::select(Type, Treatment, value = dplyr::all_of(metric)) %>%
    dplyr::filter(!is.na(value), !is.na(Type), !is.na(Treatment))
  if (!nrow(dat)) return(invisible(NULL))
  
  dat <- dat %>%
    dplyr::mutate(
      Type = factor(as.character(Type), levels = type_levels),
      Treatment = factor(toupper(as.character(Treatment)), levels = treat_levels)
    )
  
  ann_layers <- list()
  pv_to_write <- list()
  
  if (DO_KW_PAIRWISE_WITHIN_TYPE) {
    # Omnibus KW per Type
    kw <- dat %>%
      dplyr::group_by(Type) %>%
      rstatix::kruskal_test(value ~ Treatment) %>%
      rstatix::adjust_pvalue(method = "fdr") %>%
      dplyr::mutate(label = paste0("KW p=", signif(p.adj, 3)))  # character
    
    # Pairwise Wilcoxon across Treatments per Type
    pw <- dat %>%
      dplyr::group_by(Type) %>%
      rstatix::pairwise_wilcox_test(value ~ Treatment, p.adjust.method = "fdr", exact = FALSE) %>%
      rstatix::add_significance("p.adj") %>%
      rstatix::add_xy_position(x = "Treatment", scales = "free") %>%
      dplyr::mutate(label = sprintf("%.3g", p.adj))  # ensure character
    
    # Place KW label above each Type; give dummy group1/group2 so ggpubr knows where to draw (we hide bracket)
    ymax_type <- dat %>%
      dplyr::group_by(Type) %>%
      dplyr::summarise(ymax = max(value, na.rm = TRUE), .groups = "drop")
    
    kw <- kw %>%
      dplyr::left_join(ymax_type, by = "Type") %>%
      dplyr::mutate(
        group1 = treat_levels[1],
        group2 = treat_levels[length(treat_levels)],
        y.position = ymax * 1.10,
        p.adj.signif = NA_character_         # align columns for bind_rows
      ) %>%
      rstatix::add_x_position(x = "Treatment")
    
    ann_layers <- append(ann_layers, list(
      ggpubr::stat_pvalue_manual(
        pw, label = "label", tip.length = 0.01, hide.ns = TRUE, inherit.aes = FALSE
      ),
      ggpubr::stat_pvalue_manual(
        kw, label = "label", y.position = "y.position",
        tip.length = 0, bracket.size = 0, hide.ns = TRUE, inherit.aes = FALSE
      )
    ))
    
    pv_to_write <- append(pv_to_write, list(
      pw %>% dplyr::mutate(test = "pairwise_wilcox_within_type") %>%
        dplyr::select(Type, group1, group2, p, p.adj, p.adj.signif, label, y.position, test),
      kw %>% dplyr::mutate(test = "kruskal_within_type") %>%
        dplyr::select(Type, group1, group2, p, p.adj, p.adj.signif, label, y.position, test)
    ))
  }
  
  if (DO_TYPE_DIFF_PER_TREAT) {
    ww <- dat %>%
      dplyr::group_by(Treatment) %>%
      rstatix::wilcox_test(value ~ Type) %>%
      rstatix::adjust_pvalue(method = "fdr") %>%
      rstatix::add_significance("p.adj") %>%
      rstatix::add_x_position(x = "Type") %>%
      rstatix::add_y_position(fun = "max", step.increase = 0.15) %>%
      dplyr::mutate(label = sprintf("%.3g", p.adj))  # ensure character
    
    ann_layers <- append(ann_layers, list(
      ggpubr::stat_pvalue_manual(
        ww, label = "label", tip.length = 0.01, hide.ns = TRUE, inherit.aes = FALSE
      )
    ))
    
    pv_to_write <- append(pv_to_write, list(
      ww %>% dplyr::mutate(test = "wilcox_type_diff_per_treat") %>%
        dplyr::select(Treatment, group1, group2, p, p.adj, p.adj.signif, label, y.position, test)
    ))
  }
  
  # Plot
  pd <- position_dodge(width = 0.75)
  p <- ggplot(dat, aes(x = Type, y = value, fill = Treatment)) +
    geom_boxplot(width = 0.7, outlier.shape = NA, position = pd) +
    geom_jitter(aes(color = Treatment),
                position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75),
                alpha = 0.6, size = 1.6, show.legend = FALSE) +
    ann_layers +
    labs(title = paste0(plant_name, " — ", metric),
         x = NULL, y = metric) +
    scale_fill_manual(values = treat_cols, drop = FALSE) +
    scale_color_manual(values = treat_cols, drop = FALSE) +
    mytheme1 +
    theme(
      panel.grid.major.x = element_blank(),
      legend.position = "right"
    )
  
  dir_create(outdir)
  fn_base <- file.path(outdir, paste0("alpha_", plant_name, "_", metric, "_Type-Treatment"))
  ggsave(paste0(fn_base, ".png"), p, width = 9.5, height = 6, dpi = 300)
  ggsave(paste0(fn_base, ".svg"), p, width = 9.5, height = 6)
  
  # Write p-values if present
  if (length(pv_to_write)) {
    # Make sure all have the same columns
    common_cols <- c("Type","Treatment","group1","group2","p","p.adj","p.adj.signif","label","y.position","test")
    pv_norm <- lapply(pv_to_write, function(d) {
      for (nm in setdiff(common_cols, names(d))) d[[nm]] <- NA
      d <- d[, intersect(common_cols, names(d)), drop = FALSE]
      # keep column order as in common_cols
      d <- d[, common_cols[common_cols %in% names(d)], drop = FALSE]
      d
    })
    readr::write_csv(dplyr::bind_rows(pv_norm), paste0(fn_base, "_pvalues.csv"))
  }
  
  invisible(p)
}

## ---------------- Load once ---------------- ##
message("Loading phyloseq: ", ps_file)
ps_all <- readRDS(ps_file)

# Basic cleaning / harmonization once
sd_all <- sample_data(ps_all) %>% data.frame()
if (!all(c("Plant","Type","Treatment") %in% colnames(sd_all))) {
  stop("Metadata must contain Plant, Type, Treatment.")
}

# Normalize labels globally to match factors
sample_data(ps_all)$Plant     <- case_when(
  grepl("^corn$",  sd_all$Plant,  ignore.case=TRUE) ~ "Corn",
  grepl("^wheat$", sd_all$Plant,  ignore.case=TRUE) ~ "Wheat",
  TRUE ~ as.character(sd_all$Plant)
)
sample_data(ps_all)$Type      <- case_when(
  grepl("^root",  sd_all$Type,  ignore.case=TRUE) ~ "Root",
  grepl("^rhizo", sd_all$Type,  ignore.case=TRUE) ~ "Rhizosphere",
  TRUE ~ as.character(sd_all$Type)
)
sample_data(ps_all)$Treatment <- toupper(as.character(sd_all$Treatment))

## ---------------- Per-Plant pipeline ---------------- ##
for (plant in PLANTS) {
  message("=== Processing Plant: ", plant, " ===")
  
  # subset to this plant
  ps <- subset_samples(ps_all, Plant == plant)
  
  # keep reasonably sequenced samples
  ps <- prune_samples(sample_sums(ps) > 1000, ps)
  
  # rarefy within-plant to its own min depth
  min_depth <- min(sample_sums(ps))
  cat("[", plant, "] min depth:", min_depth, "\n")
  if (is.infinite(min_depth) || is.na(min_depth)) {
    message("No samples after filtering for plant ", plant, ". Skipping.")
    next
  }
  
  ps11 <- phyloseq::rarefy_even_depth(ps, sample.size = min_depth, rngseed = 1, verbose = FALSE)
  ps11 <- phyloseq::filter_taxa(ps11, function(x) sum(x) > 0, prune = TRUE)
  
  # Build alpha table
  mapping <- sample_data(ps11) %>% data.frame()
  report  <- alpha_from_ps(ps11)
  
  mapping2 <- mapping %>% tibble::rownames_to_column("SampleID")
  alp <- dplyr::inner_join(mapping2, report, by = "SampleID")
  
  alp2 <- alp %>%
    dplyr::mutate(
      Type      = factor(Type,      levels = type_levels),
      Treatment = factor(toupper(as.character(Treatment)), levels = treat_levels),
      Plant     = factor(plant, levels = PLANTS)
    )
  
  # Output folder per plant
  outdir <- file.path(res1path, paste0("alpha_", plant, "_Type_Treatment"))
  dir_create(outdir)
  
  # sanity table
  ct <- alp2 %>%
    dplyr::count(Type, Treatment) %>%
    tidyr::pivot_wider(names_from = Treatment, values_from = n, values_fill = 0)
  print(ct)
  
  # Save full alpha+metadata
  readr::write_csv(alp2, file.path(outdir, paste0("alpha_metrics_with_metadata_", plant, ".csv")))
  
  # Plot all metrics for this plant
  for (m in metrics) {
    message("  [", plant, "] Saving: ", m)
    plot_metric_type_treat(alp2, m, outdir, plant_name = plant)
  }
}

message("Done. See outputs under: ", res1path)
