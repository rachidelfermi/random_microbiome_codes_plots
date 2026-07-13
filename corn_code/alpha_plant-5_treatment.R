#!/usr/bin/env Rscript

## ==========================================================
## Alpha diversity — many metrics, grouped by Plant × Treatment
## Layout: x = Plant (Corn, Wheat); fill/dodge = Treatment (T1–T5)
## Stats: Wilcoxon between plants per Treatment + KW within Plant
## Outputs: PNG, SVG, and p-value CSV per metric + master CSV of metrics
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(magrittr)
  library(fs)
  library(phyloseq)
  library(vegan)
  library(ggpubr)
  library(rstatix)
  library(ggClusterNet)
  library(RColorBrewer)
})

## -------- paths --------
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
setwd(path)

ps_file <- "phyloseq_obj_its.rds"

result_path <- file.path(path, "result_and_plot")
dir_create(result_path)
res1path   <- file.path(result_path, "Base_diversity")
dir_create(res1path)
alppath    <- file.path(res1path, "alpha_plant_treatement")
dir_create(alppath)

## -------- theme --------
mytheme1 <- theme_bw() + theme(
  panel.background = element_blank(),
  panel.grid       = element_blank(),
  legend.position  = "right",
  legend.title     = element_blank(),
  legend.background= element_blank(),
  legend.key       = element_blank(),
  plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
  axis.title.x     = element_text(face = "bold", size = 14, colour = "black"),
  axis.title.y     = element_text(face = "bold", size = 14, colour = "black"),
  axis.text.x      = element_text(face = "bold", size = 12, colour = "black"),
  axis.text.y      = element_text(face = "bold", size = 12, colour = "black"),
  legend.text      = element_text(face = "bold", size = 12, colour = "black")
)

## -------- load phyloseq --------
message("Loading phyloseq: ", ps_file)
ps <- readRDS(ps_file)

# keep reasonably sequenced samples
ps <- prune_samples(sample_sums(ps) > 1000, ps)

## -------- rarefy to min depth --------
min_depth <- min(sample_sums(ps))
cat("Minimum sample size across all samples is:", min_depth, "\n")

ps11 <- phyloseq::rarefy_even_depth(ps, sample.size = min_depth, rngseed = 1, verbose = FALSE)
ps11 <- phyloseq::filter_taxa(ps11, function(x) sum(x) > 0, prune = TRUE)

## -------- metadata --------
mapping <- sample_data(ps11) %>% data.frame()
if (!all(c("Plant","Treatment") %in% colnames(mapping))) {
  stop("Metadata must contain columns 'Plant' and 'Treatment'.")
}

## -------- tidy labels & factors --------
# Normalize Plant values
mapping <- mapping %>%
  mutate(
    Plant = case_when(
      grepl("^corn$",  Plant, ignore.case = TRUE) ~ "Corn",
      grepl("^wheat$", Plant, ignore.case = TRUE) ~ "Wheat",
      TRUE ~ as.character(Plant)
    ),
    Plant = factor(Plant, levels = c("Corn","Wheat"))
  )

# Treatment levels (T1..T5). If your study has a subset, it will auto-trim.
treat_lvls_all <- paste0("T", 1:10)           # allow up to T10 safely
present        <- intersect(treat_lvls_all, unique(mapping$Treatment))
mapping$Treatment <- factor(as.character(mapping$Treatment), levels = present)

## -------- count matrix (samples x OTUs) --------
count <- as.data.frame(t(ggClusterNet::vegan_otu(ps11)))
x <- t(count)  # rows = samples, cols = OTUs

## -------- helpers --------
row_sum  <- function(m) rowSums(m, na.rm = TRUE)
row_maxp <- function(m) {
  apply(m, 1, function(v) if (sum(v) == 0) NA_real_ else max(v / sum(v)))
}
row_singletons <- function(m) apply(m, 1, function(v) sum(v == 1, na.rm = TRUE))

## -------- alpha metrics --------
Shannon      <- vegan::diversity(x, index = "shannon")
Simpson      <- vegan::diversity(x, index = "simpson")
Inv_Simpson  <- vegan::diversity(x, index = "invsimpson")
S            <- vegan::specnumber(x)
N            <- row_sum(x)

est          <- vegan::estimateR(x)
Richness     <- est[1, ]
Chao1        <- est[2, ]
ACE          <- est[4, ]

Pielou_evenness  <- ifelse(S > 1, Shannon / log(S), NA_real_)
Heip_evenness    <- ifelse(S > 1, (exp(Shannon) - 1) / (S - 1), NA_real_)
Dominance        <- 1 - Simpson
BergerParker     <- row_maxp(x)
Simpson_evenness <- ifelse(S > 0, Inv_Simpson / S, NA_real_)

Hill_q0 <- S
Hill_q1 <- exp(Shannon)
Hill_q2 <- Inv_Simpson

Menhinick <- ifelse(N > 0, S / sqrt(N), NA_real_)
Margalef  <- ifelse(N > 0, (S - 1) / log(N), NA_real_)
F1 <- row_singletons(x)
Goods_coverage <- ifelse(N > 0, 1 - (F1 / N), NA_real_)

suppressWarnings({
  Fisher_alpha <- tryCatch(vegan::fisher.alpha(x), error = function(e) rep(NA_real_, nrow(x)))
})

Faith_PD <- rep(NA_real_, nrow(x))
if (!is.null(phy_tree(ps11, errorIfNULL = FALSE))) {
  tr <- phy_tree(ps11)
  if (!is.null(tr$edge.length) && requireNamespace("picante", quietly = TRUE)) {
    comm <- as.data.frame(x)
    comm <- comm[, intersect(colnames(comm), tr$tip.label), drop = FALSE]
    keep <- rowSums(comm) > 0
    PDres <- picante::pd(comm[keep, , drop = FALSE], tr, include.root = TRUE)
    Faith_PD[keep] <- PDres$PD
  } else if (!is.null(tr) && is.null(tr$edge.length)) {
    message("Phylogenetic tree has no edge lengths; skipping Faith's PD.")
  }
}

## -------- assemble metrics table --------
report <- data.frame(
  Shannon          = Shannon,
  Simpson          = Simpson,
  Inv_Simpson      = Inv_Simpson,
  Pielou_evenness  = Pielou_evenness,
  Heip_evenness    = Heip_evenness,
  Simpson_evenness = Simpson_evenness,
  Dominance        = Dominance,
  BergerParker     = BergerParker,
  Hill_q0          = Hill_q0,
  Hill_q1          = Hill_q1,
  Hill_q2          = Hill_q2,
  Menhinick        = Menhinick,
  Margalef         = Margalef,
  Goods_coverage   = Goods_coverage,
  Richness         = Richness,
  Chao1            = Chao1,
  ACE              = ACE,
  Faith_PD         = Faith_PD,
  check.names = TRUE
)

## -------- merge with metadata --------
alp <- merge(mapping, report, by = "row.names", all = FALSE)
colnames(alp)[1] <- "SampleID"

alp2 <- alp %>%
  dplyr::select(SampleID, Plant, Treatment, dplyr::everything()) %>%
  filter(!is.na(Plant), !is.na(Treatment))

## -------- metrics to plot --------
metrics <- c("Shannon","Simpson","Inv_Simpson","Pielou_evenness","Heip_evenness",
             "Simpson_evenness","Dominance","BergerParker",
             "Hill_q0","Hill_q1","Hill_q2",
             "Menhinick","Margalef","Goods_coverage",
             "Richness","Chao1","ACE","Faith_PD")

## -------- colors for Treatment --------
n_treat <- nlevels(alp2$Treatment)
if (n_treat <= 8) {
  treat_cols <- setNames(brewer.pal(max(3, n_treat), "Set2")[seq_len(n_treat)], levels(alp2$Treatment))
} else {
  treat_cols <- setNames(colorRampPalette(brewer.pal(12, "Set3"))(n_treat), levels(alp2$Treatment))
}

## -------- plotting helper --------
plot_metric_grouped <- function(df, metric, outdir) {
  if (!metric %in% colnames(df)) return(invisible(NULL))
  dat <- df %>%
    dplyr::select(Plant, Treatment, value = dplyr::all_of(metric)) %>%
    dplyr::filter(!is.na(value), !is.na(Plant), !is.na(Treatment))
  if (nrow(dat) == 0) return(invisible(NULL))
  
  # (A) Between plants per treatment: Corn vs Wheat (Wilcoxon)
  between_tests <- dat %>%
    group_by(Treatment) %>%
    wilcox_test(value ~ Plant, detailed = TRUE) %>%
    adjust_pvalue(method = "fdr") %>%
    add_significance("p.adj") %>%
    mutate(group1 = "Corn", group2 = "Wheat") %>%
    add_x_position(x = "Plant", group = "Treatment", dodge = 0.8) %>%
    add_y_position(fun = "max", step.increase = 0.20)
  
  # (B) Within each plant across treatments: Kruskal–Wallis (one p per Plant)
  kw_tests <- dat %>%
    group_by(Plant) %>%
    kruskal_test(value ~ Treatment) %>%
    mutate(
      label = paste0("KW p=", signif(p, 3)),
      y.position = tapply(dat$value, dat$Plant, max, na.rm = TRUE)[Plant] * 1.12,
      x.position = Plant
    )
  
  between_tests$label <- signif(between_tests$p.adj, 3)
  
  pd <- position_dodge(width = 0.8)
  ymax <- max(dat$value, na.rm = TRUE)
  
  p <- ggplot(dat, aes(x = Plant, y = value, fill = Treatment)) +
    geom_boxplot(width = 0.65, outlier.shape = NA, position = pd) +
    geom_jitter(aes(color = Treatment),
                position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
                alpha = 0.6, size = 1.6, show.legend = FALSE) +
    stat_pvalue_manual(between_tests,
                       label = "label", tip.length = 0.01,
                       bracket.nudge.y = 0.06, hide.ns = TRUE,
                       inherit.aes = FALSE) +
    # KW labels as text above each Plant column
    geom_text(
      data = kw_tests,
      aes(x = x.position, y = y.position, label = label),
      inherit.aes = FALSE, fontface = "bold", size = 3.5, vjust = -0.2
    ) +
    labs(title = paste0(metric), x = NULL, y = metric) +
    scale_fill_manual(values = treat_cols, drop = FALSE) +
    scale_color_manual(values = treat_cols, drop = FALSE) +
    mytheme1 +
    coord_cartesian(ylim = c(NA, ymax * 1.25))
  
  fn_base <- file.path(outdir, paste0("alpha_", metric, "_Plant-Treatment_grouped"))
  p
  ggsave(paste0(fn_base, ".png"), p, width = 9, height = 5, dpi = 300)
  ggsave(paste0(fn_base, ".svg"), p, width = 9, height = 5)
  
  # Save p-values
  pv <- dplyr::bind_rows(
    between_tests %>% mutate(comparison_scope = "between_plants_per_treatment") %>%
      dplyr::select(comparison_scope, Treatment, group1, group2, p, p.adj, p.adj.signif, y.position),
    kw_tests %>% mutate(comparison_scope = "within_plant_KW") %>%
      dplyr::select(comparison_scope, Plant, p)
  )
  readr::write_csv(pv, paste0(fn_base, "_pvalues.csv"))
  invisible(p)
}

## -------- run for all metrics --------
for (m in metrics) {
  message("Saving: ", m)
  plot_metric_grouped(alp2, m, alppath)
}

## -------- write full alpha table --------
readr::write_csv(alp2, file.path(alppath, "alpha_metrics_with_metadata.csv"))
message("Done. Outputs in: ", alppath)

