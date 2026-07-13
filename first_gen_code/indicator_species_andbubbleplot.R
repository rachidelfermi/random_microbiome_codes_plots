#!/usr/bin/env Rscript
############################################################
## Indicator species analysis + Figure-style plot
## ITS microbiome — Root / Rhizosphere / Shoot
##
## Plot mapping:
##   x     = IndVal score (Specificity × Fidelity)
##   y     = Taxon (user-defined level)
##   color = Group (sample_type)
##   size  = -log10(p-value)
############################################################


## ===============================
## 1. LIBRARIES
## ===============================
suppressPackageStartupMessages({
  library(phyloseq)
  library(indicspecies)
  library(tidyverse)
  library(ggplot2)
  library(fs)
})

## ===============================
## 2. PATHS & INPUT
## ===============================
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisia microbiome analysis_ITS"
setwd(path)

ps <- readRDS("phyloseq_ITS.rds")

outdir <- file.path(
  path, "result_and_plot", "indicator_output")
dir_create(outdir)


## ===============================
## 0. USER PARAMETERS
## ===============================
TAX_LEVEL <- "Family"    # "Genus", "Family", "Order", "Class", "Phylum"
TOP_N     <- 25         # top indicators per group (set NULL for all)
P_CUTOFF  <- 0.05

## ===============================
## 3. METADATA SYNCHRONIZATION
## ===============================

ps <- prune_samples(sample_sums(ps) > 0, ps)

meta <- as(sample_data(ps), "data.frame")
meta$sample_type <- trimws(as.character(meta$sample_type))
meta$sample_type <- factor(
  meta$sample_type,
  levels = c("Rhizosphere", "Root", "Shoot")
)

# Remove NA sample_type (replicate-filter artefacts)
if (any(is.na(meta$sample_type))) {
  keep_ids <- rownames(meta)[!is.na(meta$sample_type)]
  ps <- prune_samples(keep_ids, ps)
  meta <- as(sample_data(ps), "data.frame")
}

stopifnot(!any(is.na(meta$sample_type)))
sample_data(ps) <- meta

cat("\nReplicates per sample_type:\n")
print(table(meta$sample_type))

## ===============================
## 4. INDICATOR SPECIES ANALYSIS
## ===============================

asv_tab <- t(otu_table(ps))
groups  <- factor(meta$sample_type)

set.seed(123)
ind <- multipatt(
  asv_tab,
  groups,
  func    = "IndVal.g",
  duleg   = TRUE,
  control = how(nperm = 999)
)

## ===============================
## 5. EXTRACT SIGNIFICANT ASVs
## ===============================

ind_df <- as.data.frame(ind$sign)
ind_df$ASV <- rownames(ind_df)

ind_df <- ind_df %>%
  filter(p.value <= P_CUTOFF)

if (nrow(ind_df) == 0) {
  stop("No significant indicator ASVs detected.")
}

## ===============================
## 6. ADD TAXONOMY
## ===============================

tax_df <- as.data.frame(tax_table(ps))
tax_df$ASV <- rownames(tax_df)

stopifnot(TAX_LEVEL %in% colnames(tax_df))

ind_df <- left_join(ind_df, tax_df, by = "ASV")

## ===============================
## 7. MAP GROUP & CALCULATE −log10(p)
## ===============================

ind_df <- ind_df %>%
  mutate(
    Group = levels(groups)[index],
    logP  = -log10(p.value),
    Taxon = .data[[TAX_LEVEL]]
  ) %>%
  filter(!is.na(Taxon), Taxon != "")

## ===============================
## 8. AGGREGATE AT TAXONOMIC LEVEL
## ===============================
## Mean IndVal and mean −log10(p) per Taxon × Group

plot_df <- ind_df %>%
  group_by(Group, Taxon) %>%
  summarise(
    IndVal = mean(stat, na.rm = TRUE),
    logP   = mean(logP, na.rm = TRUE),
    .groups = "drop"
  )

## ===============================
## 9. OPTIONAL: KEEP TOP N PER GROUP
## ===============================

if (!is.null(TOP_N)) {
  plot_df <- plot_df %>%
    arrange(Group, desc(IndVal)) %>%
    group_by(Group) %>%
    slice_head(n = TOP_N) %>%
    ungroup()
}

## ===============================
## 10. ORDER TAXA FOR PLOTTING
## ===============================

plot_df$Taxon <- factor(
  plot_df$Taxon,
  levels = rev(unique(plot_df$Taxon))
)

## ===============================
## 11. FIGURE-STYLE PLOT
## ===============================

p <- ggplot(
  plot_df,
  aes(
    x     = IndVal,
    y     = Taxon,
    color = Group,
    size  = logP
  )
) +
  geom_point(alpha = 0.85) +
  scale_color_manual(
    values = c(
      "Rhizosphere" = "#e31a1c",
      "Root"        = "#1f78b4",
      "Shoot"       = "#33a02c"
    )
  ) +
  scale_size_continuous(
    range = c(2.5, 8),
    name  = expression(-log[10](p))
  ) +
  labs(
    x = "IndVal Score (Specificity × Fidelity)",
    y = TAX_LEVEL,
    color = "Group"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.y  = element_text(size = 10, face = "bold"),
    axis.title   = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    plot.margin  = margin(10, 20, 10, 10)
  )

print(p)

## ===============================
## 12. SAVE
## ===============================

ggsave(
  file.path(outdir, paste0("Figure_IndVal_", TAX_LEVEL, ".png")),
  p, width = 10, height = 8, dpi = 600, units = "in"
)

ggsave(
  file.path(outdir, paste0("Figure_IndVal_", TAX_LEVEL, ".pdf")),
  p, width = 10, height = 8, units = "in"
)

message("✅ IndVal figure generated successfully")
message("📁 Output dir: ", outdir)
