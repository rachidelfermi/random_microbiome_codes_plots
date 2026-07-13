#!/usr/bin/env Rscript

## ==========================================================
## Alpha diversity (Parkinson vs Control)
## GLOBAL (all origins mixed)
## + Stratified by Origin
## ==========================================================

suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(vegan)
  library(rstatix)
  library(fs)
  library(broom)
})

## ---------------- User Parameters ---------------- ##
path    <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
ps_file <- "physeq_obj_PRK.rds"

OUTDIR      <- file.path(path, "result_and_plot_glob", "Base_diversity", "alphadiversity_global")
DIR_ALL     <- file.path(OUTDIR, "alpha_all")
DIR_ORIGIN  <- file.path(OUTDIR, "alpha_by_origin")

dir_create(OUTDIR)
dir_create(DIR_ALL)
dir_create(DIR_ORIGIN)

## ---------------- Load phyloseq ---------------- ##
setwd(path)
ps <- readRDS(ps_file)

ps <- prune_samples(sample_sums(ps) > 800, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

## ---------------- Compute alpha metrics ---------------- ##
alpha_from_ps <- function(ps_obj) {
  
  mat <- as(otu_table(ps_obj), "matrix")
  if (taxa_are_rows(ps_obj)) mat <- t(mat)
  rownames(mat) <- sample_names(ps_obj)
  
  Shannon     <- vegan::diversity(mat, index = "shannon")
  Simpson     <- vegan::diversity(mat, index = "simpson")
  Inv_Simpson <- vegan::diversity(mat, index = "invsimpson")
  S           <- vegan::specnumber(mat)
  est         <- vegan::estimateR(mat)
  
  Richness <- est[1, ]
  Chao1    <- est[2, ]
  ACE      <- est[4, ]
  
  Pielou_evenness <- ifelse(S > 1, Shannon / log(S), NA_real_)
  
  data.frame(
    SampleID = rownames(mat),
    Shannon, Simpson, Inv_Simpson,
    Pielou_evenness, Richness, Chao1, ACE,
    check.names = TRUE
  )
}

report <- alpha_from_ps(ps)

meta <- sample_data(ps) %>%
  data.frame() %>%
  tibble::rownames_to_column("SampleID")

alpha_df <- inner_join(meta, report, by = "SampleID") %>%
  mutate(
    Condition = factor(Condition, levels = c("Control", "Pd")),
    Origin    = factor(Origin)
  )

## ---------------- Metrics ---------------- ##
alpha_metrics <- c("Shannon","Simpson","Inv_Simpson",
                   "Pielou_evenness","Richness","Chao1","ACE")

mytheme <- theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(face = "bold", size = 13),
    axis.text  = element_text(size = 11),
    strip.text = element_text(face = "bold", size = 12)
  )

## ---------------- Loop ---------------- ##
for (m in alpha_metrics) {
  
  message("Processing metric: ", m)
  
  dat <- alpha_df %>% filter(!is.na(.data[[m]]))
  if (nrow(dat) == 0) next
  
  ## ==========================================================
  ## 1️⃣ GLOBAL PD vs Control (adjusted for Origin)
  ## ==========================================================
  
  lm_global <- broom::tidy(
    lm(as.formula(paste(m, "~ Condition + Origin")), data = dat)
  )
  
  readr::write_csv(
    lm_global,
    file.path(DIR_ALL, paste0("alpha_", m, "_LinearModel_Condition_plus_Origin.csv"))
  )
  
  p_global <- ggplot(dat, aes(x = Condition, y = .data[[m]], fill = Condition)) +
    geom_violin(trim = FALSE, alpha = 0.8, color = "black") +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.5, size = 1.1) +
    scale_fill_manual(values = c("Control"="#1F77B4","Pd"="#D62728")) +
    labs(x = NULL, y = m) +
    mytheme +
    theme(legend.position = "none")
  
  ggsave(
    file.path(DIR_ALL, paste0("alpha_", m, "_PDvsControl_GLOBAL.png")),
    p_global, width = 7, height = 5, dpi = 300
  )
  
  ## ==========================================================
  ## 2️⃣ PD vs Control per Origin
  ## ==========================================================
  
  wilcox_origin <- dat %>%
    group_by(Origin) %>%
    wilcox_test(as.formula(paste(m, "~ Condition"))) %>%
    adjust_pvalue(method = "fdr") %>%
    add_significance("p.adj")
  
  readr::write_csv(
    wilcox_origin,
    file.path(DIR_ORIGIN, paste0("alpha_", m, "_Wilcoxon_perOrigin.csv"))
  )
  
  p_origin <- ggplot(dat, aes(x = Condition, y = .data[[m]], fill = Condition)) +
    geom_violin(trim = FALSE, alpha = 0.8, color = "black") +
    geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.5, size = 1.1) +
    facet_wrap(~ Origin, scales = "free_y") +
    scale_fill_manual(values = c("Control"="#1F77B4","Pd"="#D62728")) +
    labs(x = NULL, y = m) +
    mytheme +
    theme(legend.position = "none")
  
  ggsave(
    file.path(DIR_ORIGIN, paste0("alpha_", m, "_PDvsControl_byOrigin.png")),
    p_origin, width = 16, height = 5, dpi = 300
  )
  
  message("✅ Done for ", m)
}

## Save combined table
readr::write_csv(
  alpha_df,
  file.path(OUTDIR, "alpha_metrics_with_metadata_GLOBAL.csv")
)

message("🎯 Global + Origin analysis complete.")
