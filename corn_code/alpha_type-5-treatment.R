#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(vegan)
  library(ggpubr)
  library(rstatix)
  library(multcompView)
  library(fs)
})

## ================= USER SETTINGS =================
base_path <- "/home/bio/Genomics/dada2_github/bulbul/results/new_its"
setwd(base_path)

ps_file <- "physeq_obj_ITS.rds"   # change to ITS later
marker  <- "ITS"
## =================================================

## ================= OUTPUT =================
outdir <- file.path(base_path, paste0("alpha_", marker, "_Type_Treatment_1"))
plot_single_dir <- file.path(outdir, "plots_single")
plot_combo_dir  <- file.path(outdir, "plots_combined")
stat_dir        <- file.path(outdir, "statistics")

dir_create(c(outdir, plot_single_dir, plot_combo_dir, stat_dir), recurse = TRUE)
## ==========================================

## ================= THEME ===================
mytheme <- theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(face = "bold", size = 13),
    axis.text  = element_text(face = "bold", size = 11),
    strip.text = element_text(face = "bold", size = 12),
    legend.title = element_text(face = "bold"),
    legend.text  = element_text(size = 11)
  )

treat_cols <- c(
  T1 = "#4E79A7",
  T2 = "#F28E2B",
  T3 = "#E15759",
  T4 = "#76B7B2",
  T5 = "#59A14F"
)
## ==========================================

## ================= LOAD PHYLOSEQ ==========
ps <- readRDS(ps_file)

ps <- subset_samples(ps, Cultivar == "soybean")
ps <- prune_samples(sample_sums(ps) > 1000, ps)
ps <- filter_taxa(ps, function(x) sum(x) > 0, prune = TRUE)

if (nsamples(ps) < 2) stop("Not enough samples after filtering")
## ==========================================

## ================= RAREFACTION ============
min_depth <- min(sample_sums(ps))
ps_rar <- rarefy_even_depth(ps, min_depth, rngseed = 1, verbose = FALSE)
## ==========================================

## ================= ALPHA DIVERSITY =========
otu <- t(as(otu_table(ps_rar), "matrix"))

alpha_vals <- data.frame(
  SampleID = rownames(otu),
  Chao1    = estimateR(otu)[2, ],
  Richness = specnumber(otu),
  Shannon  = diversity(otu, "shannon"),
  Simpson  = diversity(otu, "simpson")
)

meta <- data.frame(sample_data(ps_rar))
meta$SampleID <- rownames(meta)

alp <- left_join(meta, alpha_vals, by = "SampleID") %>%
  mutate(
    Type = factor(Type, levels = c("Root", "Rhizosphere")),
    Treatment = factor(Treatment, levels = c("T1","T2","T3","T4","T5"))
  )

write_csv(alp, file.path(outdir, paste0("alpha_metrics_", marker, ".csv")))
## ==========================================

## ================= LETTER FUNCTION =========
get_letters <- function(df, metric) {
  
  pw <- df %>%
    pairwise_wilcox_test(value ~ Treatment, p.adjust.method = "fdr")
  
  write_csv(
    pw,
    file.path(stat_dir,
              paste0(metric, "_", unique(df$Type), "_pairwise_wilcox.csv"))
  )
  
  pw %>%
    mutate(comp = paste(group1, group2, sep = "-")) %>%
    select(comp, p.adj) %>%
    deframe() %>%
    multcompLetters() %>%
    .$Letters
}
## ==========================================

## ================= PLOT FUNCTION ==========
plot_metric <- function(df, metric, show_legend = TRUE) {
  
  dat <- df %>%
    select(Type, Treatment, value = all_of(metric)) %>%
    drop_na()
  
  letters_df <- dat %>%
    group_by(Type) %>%
    group_modify(~{
      let <- get_letters(.x, metric)
      tibble(
        Type = unique(.x$Type),
        Treatment = names(let),
        letter = let
      )
    })
  
  y_pos <- dat %>%
    group_by(Type, Treatment) %>%
    summarise(
      y = max(value, na.rm = TRUE) + 0.05 * diff(range(dat$value)),
      .groups = "drop"
    )
  
  p <- ggplot(dat, aes(x = Type, y = value, fill = Treatment)) +
    geom_violin(
      position = position_dodge(0.8),
      trim = FALSE,
      alpha = 0.9
    ) +
    geom_jitter(
      aes(color = Treatment),
      position = position_jitterdodge(0.12, 0.8),
      size = 1.8,
      alpha = 0.7,
      show.legend = FALSE
    ) +
    geom_text(
      data = left_join(letters_df, y_pos, by = c("Type","Treatment")),
      aes(x = Type, y = y, label = letter, group = Treatment),
      position = position_dodge(0.8),
      fontface = "bold",
      size = 4,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = treat_cols, name = "Treatment") +
    scale_color_manual(values = treat_cols) +
    labs(
      title = paste( metric),
      x = NULL,
      y = metric
    ) +
    mytheme
  
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  }
  
  p
}
## ==========================================

## ================= SINGLE METRIC PLOTS (WITH LEGEND) ============
metrics <- c("Chao1", "Richness", "Shannon", "Simpson")

plot_list <- list()

for (m in metrics) {
  message("Plotting single: ", m)
  p <- plot_metric(alp, m, show_legend = TRUE)
  
  ggsave(
    file.path(plot_single_dir, paste0(m, ".jpg")),
    p, width = 7, height = 5, dpi = 600
  )
  ggsave(
    file.path(plot_single_dir, paste0(m, ".svg")),
    p, width = 7, height = 5
  )
  
  plot_list[[m]] <- plot_metric(alp, m, show_legend = FALSE)
}
## ==========================================

## ================= COMBINED FIGURE (ONE SHARED LEGEND) ============
legend_plot <- plot_metric(alp, metrics[1], show_legend = TRUE)
shared_legend <- ggpubr::get_legend(legend_plot)

combined_panels <- ggarrange(
  plotlist = plot_list,
  ncol = 2, nrow = 2

)

final_plot <- ggarrange(
  combined_panels,
  shared_legend,
  ncol = 2,
  widths = c(3, 0.4)
)

ggsave(
  file.path(plot_combo_dir,
            paste0("Alpha_", marker, "_4metrics_combined.jpg")),
  final_plot, width = 13, height = 7, dpi = 600
)

ggsave(
  file.path(plot_combo_dir,
            paste0("Alpha_", marker, "_4metrics_combined.svg")),
  final_plot, width = 12, height = 8
)
## ==========================================

message("DONE – single plots keep legend, combined has one shared legend.")

