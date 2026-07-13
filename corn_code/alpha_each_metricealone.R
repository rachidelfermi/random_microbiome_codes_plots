#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse); library(magrittr); library(fs)
  library(phyloseq);  library(vegan)
  library(ggpubr);    library(rstatix)
  library(ggClusterNet); library(RColorBrewer)
})

## -------- paths --------
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S"
setwd(path)

ps_file <- "phyloseq_obj_16s.rds"

result_path <- file.path(path, "result_and_plot")
dir_create(result_path)

res1path   <- file.path(result_path, "Base_diversity")
dir_create(res1path)

## CHANGED: output dir focused on Type-only, Corn-only
alppath    <- file.path(res1path, "alpha_corn")
dir_create(alppath)

## -------- theme --------
mytheme1 <- theme_bw() + theme(
  panel.background = element_blank(),
  panel.grid       = element_blank(),
  legend.position  = "right",
  legend.title     = element_blank(),
  legend.background= element_blank(),
  legend.key       = element_blank(),
  plot.title       = element_text(vjust = -8.5, hjust = 0.1),
  axis.title.y     = element_text(colour = "black"),
  axis.title.x     = element_text(),
  axis.text        = element_text(),
  axis.text.x      = element_text(),
  axis.text.y      = element_text(),
  legend.text      = element_text()
)

## -------- load phyloseq --------
message("Loading phyloseq: ", ps_file)
ps <- readRDS(ps_file)

## (Optional peek) — not used anymore
# unique(sample_data(ps)$Treatment)

## CHANGED: subset to Plant = Corn BEFORE anything else
if (!"Plant" %in% colnames(sample_data(ps))) stop("Metadata must contain 'Plant'.")
ps <- subset_samples(ps,Plant = "Corn" )
ps <- prune_samples(sample_sums(ps) > 1000, ps)   # keep reasonably sequenced samples
ps <- phyloseq::filter_taxa(ps, function(x) sum(x) > 0, prune = TRUE)

if (nsamples(ps) < 2) stop("After subsetting to Plant=Corn, not enough samples remain.")

## -------- rarefy to min depth --------
min_depth <- min(sample_sums(ps))
cat("Minimum sample size across CORN samples is:", min_depth, "\n")

ps11 <- phyloseq::rarefy_even_depth(ps, sample.size = min_depth, rngseed = 1, verbose = FALSE)
ps11 <- phyloseq::filter_taxa(ps11, function(x) sum(x) > 0, prune = TRUE)

## -------- metadata --------
mapping <- sample_data(ps11) %>% data.frame()
if (!"Type" %in% colnames(mapping)) stop("Metadata must contain 'Type' (Root/Rhizosphere).")

## -------- count matrix (samples x OTUs) --------
count <- as.data.frame(t(ggClusterNet::vegan_otu(ps11)))
x <- t(count)  # rows = samples, cols = OTUs

## -------- helpers --------
row_sum  <- function(m) rowSums(m, na.rm = TRUE)
row_maxp <- function(m) {
  N <- row_sum(m)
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
  } else {
    message("Tree missing edge lengths or 'picante' not available; skipping Faith's PD.")
  }
}

## -------- assemble metrics --------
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

## -------- harmonize Type labels (keep Plant out) --------
alp2 <- alp %>%
  mutate(
    Type  = case_when(
      grepl("^root",  Type,  ignore.case = TRUE) ~ "Root",
      grepl("^rhizo", Type,  ignore.case = TRUE) ~ "Rhizosphere",
      TRUE ~ as.character(Type)
    ),
    Type  = factor(Type, levels = c("Root", "Rhizosphere"))
  )

## -------- metrics to plot --------
metrics <- c("Shannon","Simpson","Inv_Simpson","Pielou_evenness","Heip_evenness",
             "Simpson_evenness","Dominance","BergerParker",
             "Hill_q0","Hill_q1","Hill_q2",
             "Menhinick","Margalef","Goods_coverage",
             "Richness","Chao1","ACE","Faith_PD")

## -------- colors for Type --------
type_cols <- c("Root" = "#66C2A5", "Rhizosphere" = "#FC8D62")

## -------- plotting helper: TYPE-only (Root vs Rhizosphere, all Corn) --------
plot_metric_by_type <- function(df, metric, outdir) {
  if (!metric %in% colnames(df)) return(invisible(NULL))
  dat <- df %>%
    dplyr::select(Type, value = dplyr::all_of(metric)) %>%
    dplyr::filter(!is.na(value), !is.na(Type))
  
  if (nrow(dat) == 0 || n_distinct(dat$Type) < 2) return(invisible(NULL))
  
  # Single Wilcoxon: Root vs Rhizosphere across Corn samples
  test_res <- wilcox_test(dat, value ~ Type) %>%
    adjust_pvalue(method = "fdr") %>%
    add_significance("p.adj")
  
  test_res$label <- signif(test_res$p.adj, 3)
  
  # position for p-value
  # position for p-value (add group1/group2 for ggpubr compatibility)
  ymax <- max(dat$value, na.rm = TRUE)
  # make sure Type levels are Root, Rhizosphere in that order:
  dat$Type <- factor(dat$Type, levels = c("Root", "Rhizosphere"))
  
  pdat <- data.frame(
    group1      = "Root",
    group2      = "Rhizosphere",
    xmin        = 1,
    xmax        = 2,
    y.position  = ymax * 1.05,
    label       = test_res$label
  )
  
  
  p <- ggplot(dat, aes(x = Type, y = value, fill = Type)) +
    geom_boxplot(width = 0.65, outlier.shape = NA) +
    geom_jitter(aes(color = Type), width = 0.12, alpha = 0.6, size = 1.6, show.legend = FALSE) +
    stat_pvalue_manual(pdat, xmin = "xmin", xmax = "xmax", y.position = "y.position",
                       label = "label", tip.length = 0.01, inherit.aes = FALSE, hide.ns = TRUE) +
    labs(title = paste0(metric),
         x = NULL, y = metric) +
    scale_fill_manual(values = type_cols) +
    scale_color_manual(values = type_cols) +
    mytheme1 +
    theme(
      panel.grid.major.x = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.title.x = element_text(face = "bold", size = 14, colour = "black"),
      axis.title.y = element_text(face = "bold", size = 14, colour = "black"),
      axis.text.x  = element_text(face = "bold", size = 12, colour = "black"),
      axis.text.y  = element_text(face = "bold", size = 12, colour = "black"),
      legend.position = "none"
    ) +
    coord_cartesian(ylim = c(NA, ymax * 1.15))
  
  fn_base <- file.path(outdir, paste0("alpha_", metric, "_TYPE_only_CORN"))
  ggsave(paste0(fn_base, ".png"), p, width = 7, height = 5, dpi = 300)
  ggsave(paste0(fn_base, ".svg"), p, width = 7, height = 5)
  
  # Save p-values
  pv <- test_res %>% dplyr::select(group1, group2, p, p.adj, p.adj.signif)
  readr::write_csv(pv, paste0(fn_base, "_pvalues.csv"))
  
  invisible(p)
}

## -------- run for all metrics --------
for (m in metrics) {
  message("Saving: ", m)
  plot_metric_by_type(alp2, m, alppath)
}

## -------- write full alpha table --------
readr::write_csv(alp2, file.path(alppath, "alpha_metrics_with_metadata_CORN.csv"))
message("Done. Outputs in: ", alppath)

