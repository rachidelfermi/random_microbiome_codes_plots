#!/usr/bin/env Rscript

## ==========================================================
## Alpha diversity — 3 levels: Plant × Type × Treatment
## Facets: Type (rows) × Plant (columns)
## X: Treatment (T1–T5); fill: Treatment
## Optional stats: KW + pairwise Wilcoxon within each facet
## Outputs: PNG, SVG, p-value CSVs, and full alpha table
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(phyloseq)
  library(vegan)
  library(ggpubr)
  library(rstatix)
})

## ---------------- User params ---------------- ##
# Toggle statistical overlays
DO_KW_PAIRWISE <- TRUE      # KW + pairwise Wilcoxon across Treatments per facet

# Paths
path    <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
ps_file <- "phyloseq_obj_its.rds"

## ---------------- Setup ---------------- ##
setwd(path)
out_base <- file.path(path, "result_and_plot", "Base_diversity", "alpha_plant_type_treatment_3level")
fs::dir_create(out_base)

# Theme
mytheme1 <- theme_bw() + theme(
  panel.grid       = element_blank(),
  strip.text       = element_text(face = "bold", size = 13),
  plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
  axis.title       = element_text(face = "bold", size = 14),
  axis.text        = element_text(size = 12),
  legend.position  = "right",
  legend.title     = element_blank()
)

# Factors/colors
plant_levels  <- c("Corn","Wheat")
type_levels   <- c("Root","Rhizosphere")
treat_levels  <- c("T1","T2","T3","T4","T5")
treat_cols    <- c("T1"="#4E79A7","T2"="#F28E2B","T3"="#E15759","T4"="#76B7B2","T5"="#59A14F")

metrics <- c("Shannon","Simpson","Inv_Simpson","Pielou_evenness","Heip_evenness",
             "Simpson_evenness","Dominance","BergerParker",
             "Hill_q0","Hill_q1","Hill_q2",
             "Menhinick","Margalef","Goods_coverage",
             "Richness","Chao1","ACE","Faith_PD")

## ---------------- Functions ---------------- ##
alpha_from_ps <- function(ps_obj) {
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
    } else message("Skipping Faith's PD (no edge lengths or 'picante' not installed).")
  }
  
  data.frame(
    SampleID = rownames(mat),
    Shannon, Simpson, Inv_Simpson,
    Pielou_evenness, Heip_evenness, Simpson_evenness,
    Dominance, BergerParker,
    Hill_q0, Hill_q1, Hill_q2,
    Menhinick, Margalef, Goods_coverage,
    Richness, Chao1, ACE, Faith_PD,
    check.names = TRUE
  )
}

plot_metric_grouped3 <- function(df, metric, outdir) {
  if (!metric %in% names(df)) return(invisible(NULL))
  dat <- df %>%
    dplyr::select(Plant, Type, Treatment, value = dplyr::all_of(metric)) %>%
    dplyr::filter(!is.na(value), !is.na(Plant), !is.na(Type), !is.na(Treatment)) %>%
    dplyr::mutate(
      Plant = factor(Plant, levels = plant_levels),
      Type  = factor(Type,  levels = type_levels),
      Treatment = factor(toupper(as.character(Treatment)), levels = treat_levels)
    )
  if (!nrow(dat)) return(invisible(NULL))
  
  # ----- stats inside each facet (Plant×Type) -----
  pv_list <- list()
  ann_layers <- list()
  if (DO_KW_PAIRWISE) {
    kw <- dat %>%
      dplyr::group_by(Plant, Type) %>%
      rstatix::kruskal_test(value ~ Treatment) %>%
      rstatix::adjust_pvalue(method = "fdr") %>%
      dplyr::mutate(label = paste0("KW p=", signif(p.adj, 3)))
    
    pw <- dat %>%
      dplyr::group_by(Plant, Type) %>%
      rstatix::pairwise_wilcox_test(value ~ Treatment, p.adjust.method = "fdr", exact = FALSE) %>%
      rstatix::add_significance("p.adj") %>%
      rstatix::add_xy_position(x = "Treatment", scales = "free") %>%
      dplyr::mutate(label = sprintf("%.3g", p.adj))
    
    ymax <- dat %>% dplyr::group_by(Plant, Type) %>%
      dplyr::summarise(ymax = max(value, na.rm = TRUE), .groups = "drop")
    
    kw <- kw %>%
      dplyr::left_join(ymax, by = c("Plant","Type")) %>%
      dplyr::mutate(
        group1 = treat_levels[1],
        group2 = treat_levels[length(treat_levels)],
        y.position = ymax * 1.10,
        p.adj.signif = NA_character_
      ) %>%
      rstatix::add_x_position(x = "Treatment")
    
    ann_layers <- append(ann_layers, list(
      ggpubr::stat_pvalue_manual(pw, label = "label", tip.length = 0.01,
                                 hide.ns = TRUE, inherit.aes = FALSE),
      ggpubr::stat_pvalue_manual(kw, label = "label", y.position = "y.position",
                                 tip.length = 0, bracket.size = 0,
                                 hide.ns = TRUE, inherit.aes = FALSE)
    ))
    
    pv_list <- list(
      pw %>% dplyr::mutate(test = "pairwise_wilcox_within_facet") %>%
        dplyr::select(Plant, Type, group1, group2, p, p.adj, p.adj.signif, label, y.position, test),
      kw %>% dplyr::mutate(test = "kruskal_within_facet") %>%
        dplyr::select(Plant, Type, group1, group2, p, p.adj, p.adj.signif, label, y.position, test)
    )
  }
  
  # ----- plot -----
  p <- ggplot(dat, aes(x = Treatment, y = value, fill = Treatment)) +
    geom_boxplot(width = 0.72, outlier.shape = NA) +
    geom_jitter(aes(color = Treatment),
                position = position_jitter(width = 0.12, height = 0, seed = 1),
                alpha = 0.65, size = 1.6, show.legend = FALSE) +
    ann_layers +
    facet_grid(Type ~ Plant, scales = "free_x", space = "free_x") +
    labs(title = metric, x = NULL, y = metric) +
    scale_fill_manual(values = treat_cols) +
    scale_color_manual(values = treat_cols) +
    mytheme1
  
  fn_base <- file.path(outdir, paste0("alpha_", metric, "_Plant-Type-Treatment_facets"))
  ggsave(paste0(fn_base, ".png"), p, width = 11, height = 7, dpi = 300)
  ggsave(paste0(fn_base, ".svg"), p, width = 11, height = 7)
  
  # Save p-values if computed
  if (length(pv_list)) {
    common_cols <- c("Plant","Type","group1","group2","p","p.adj","p.adj.signif","label","y.position","test")
    norm <- lapply(pv_list, function(d) {
      for (nm in setdiff(common_cols, names(d))) d[[nm]] <- NA
      d <- d[, common_cols, drop = FALSE]
      d
    })
    readr::write_csv(dplyr::bind_rows(norm), paste0(fn_base, "_pvalues.csv"))
  }
  
  invisible(p)
}

## ---------------- Pipeline ---------------- ##
message("Loading phyloseq: ", ps_file)
ps <- readRDS(ps_file)

# Filter and rarefy **globally** so Corn/Wheat are comparable
ps <- prune_samples(sample_sums(ps) > 1000, ps)
min_depth <- min(sample_sums(ps))
cat("Global min depth:", min_depth, "\n")
ps11 <- phyloseq::rarefy_even_depth(ps, sample.size = min_depth, rngseed = 1, verbose = FALSE)
ps11 <- phyloseq::filter_taxa(ps11, function(x) sum(x) > 0, prune = TRUE)

# Metadata
mapping <- sample_data(ps11) %>% data.frame()
stopifnot(all(c("Plant","Type","Treatment") %in% colnames(mapping)))

# Clean labels/factors
mapping$Plant     <- dplyr::case_when(
  grepl("^corn$",  mapping$Plant,  ignore.case=TRUE) ~ "Corn",
  grepl("^wheat$", mapping$Plant,  ignore.case=TRUE) ~ "Wheat",
  TRUE ~ as.character(mapping$Plant)
)
mapping$Type      <- dplyr::case_when(
  grepl("^root",  mapping$Type,  ignore.case=TRUE) ~ "Root",
  grepl("^rhizo", mapping$Type,  ignore.case=TRUE) ~ "Rhizosphere",
  TRUE ~ as.character(mapping$Type)
)
mapping$Treatment <- toupper(as.character(mapping$Treatment))

# Alpha metrics
report  <- alpha_from_ps(ps11)
mapping2 <- mapping %>% tibble::rownames_to_column("SampleID")
alp <- dplyr::inner_join(mapping2, report, by = "SampleID")

alp2 <- alp %>%
  dplyr::mutate(
    Plant     = factor(Plant, levels = plant_levels),
    Type      = factor(Type,  levels = type_levels),
    Treatment = factor(Treatment, levels = treat_levels)
  )

# Save full table
readr::write_csv(alp2, file.path(out_base, "alpha_metrics_with_metadata.csv"))

# Plot all metrics
for (m in metrics) {
  message("Saving (3-level): ", m)
  plot_metric_grouped3(alp2, m, out_base)
}

message("Done. Figures in: ", out_base)
