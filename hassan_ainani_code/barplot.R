#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(microbiome)
  library(dplyr)
  library(tidyr)
  library(fs)
  library(forcats)
  library(readr)
})

# ---------------------- User Parameters ---------------------- #
path       <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
ps_file    <- "physeq_obj_PRK.rds"
tax_level  <- "Genus"       # e.g., "Phylum","Class","Order","Family","Genus","Species"
TOP_N      <- 20            # number of most abundant taxa to show
OUTDIR     <- file.path(path, "result_and_plot", "Base_diversity", "composition_plot")
fs::dir_create(OUTDIR)

# ---------------------- Load phyloseq ---------------------- #
setwd(path)
ps <- readRDS(ps_file)
ps <- prune_samples(sample_sums(ps) > 200, ps)

# ---------------------- Subset to Gut ---------------------- #
ps <- subset_samples(ps, Origin == "Gut")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

# ---------------------- Metadata sanity check ---------------------- #
sd <- as.data.frame(sample_data(ps))
message("Samples after filtering: ", nrow(sd))
message("Countries: ", paste(unique(sd$Country), collapse = ", "))
message("Conditions: ", paste(unique(sd$Condition), collapse = ", "))
message("Projects: ", paste(unique(sd$Project), collapse = ", "))

# ------------------ Compositional + Taxa agglomeration ------------------ #
ps_rel <- microbiome::transform(ps, "compositional")          # per-sample relative abundance
ps_glm <- tax_glom(ps_rel, taxrank = tax_level, NArm = TRUE)  # aggregate to chosen rank

# Melt to long format
g <- psmelt(ps_glm) %>%
  as_tibble() %>%
  mutate(
    Country   = factor(Country, levels = sort(unique(Country))),
    Project   = factor(Project, levels = sort(unique(Project))),
    Condition = factor(Condition, levels = c("Control", "Pd")),
    !!tax_level := as.character(.data[[tax_level]])
  )

# ------------------ Pick top taxa + collapse Others ------------------ #
taxa_totals <- g %>%
  group_by(!!sym(tax_level)) %>%
  summarise(total = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total))

top_taxa <- head(taxa_totals[[tax_level]], TOP_N)

g <- g %>%
  mutate(
    taxon_plot = if_else(.data[[tax_level]] %in% top_taxa, .data[[tax_level]], "Others"),
    taxon_plot = factor(taxon_plot, levels = c(top_taxa, "Others"))
  )

# ------------------ Palette ------------------ #
base_cols <- c(
  "#1F77B4","#FF7F0E","#2CA02C","#D62728","#9467BD","#8C564B",
  "#E377C2","#BCBD22","#17BECF","#A05195","#F95D6A","#FFB55A",
  "#00A08A","#F2AD00","#B983FF","#E45756","#76B7B2","#4E79A7",
  "#59A14F","#EDC948","#AF7AA1","#FF9DA7","#9C755F","#00BFC4"
)
pal <- setNames(rep(base_cols, length.out = length(levels(g$taxon_plot))),
                levels(g$taxon_plot))
pal["Others"] <- "#BEBEBE"

# ---------------------- Function for Plotting ---------------------- #
plot_composition <- function(df, facet_x, facet_y, title, fname_base) {
  
  facet_avg <- df %>%
    group_by(across(all_of(c(facet_x, facet_y, "taxon_plot")))) %>%
    summarise(rel_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
    group_by(across(all_of(c(facet_x, facet_y)))) %>%
    mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
    ungroup()
  
  p <- ggplot(facet_avg, aes_string(x = facet_x, y = "rel_abund", fill = "taxon_plot")) +
    geom_bar(stat = "identity", position = "stack", width = 0.9) +
    facet_grid(as.formula(paste(facet_y, "~ .")), scales = "free_x", space = "free_x") +
    scale_fill_manual(values = pal, name = tax_level, drop = FALSE) +
    labs(
      title = title,
      x = facet_x,
      y = "Relative abundance"
    ) +
    theme_bw() +
    theme(
      panel.grid       = element_blank(),
      strip.text       = element_text(face = "bold", size = 13),
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.title.x     = element_text(face = "bold", size = 14),
      axis.title.y     = element_text(face = "bold", size = 14),
      axis.text.x      = element_text(face = "bold", size = 11, angle = 45, hjust = 1),
      axis.text.y      = element_text(size = 11),
      legend.title     = element_text(face = "bold", size = 13),
      legend.text      = element_text(size = 11),
      legend.key.height = unit(0.6, "cm"),
      legend.key.width  = unit(0.5, "cm")
    ) +
    guides(fill = guide_legend(ncol = 1)) +
    coord_cartesian(ylim = c(0, 1))
  
  print(p)
  
  ggsave(paste0(fname_base, ".png"), p, width = 12, height = 8, dpi = 300)
  ggsave(paste0(fname_base, ".svg"), p, width = 12, height = 8)
  saveRDS(p, paste0(fname_base, ".rds"))
  readr::write_csv(facet_avg, paste0(fname_base, "_aggregated.csv"))
}

# ---------------------- Plot 1: Country × Condition ---------------------- #
plot_composition(
  df = g,
  facet_x = "Country",
  facet_y = "Condition",
  title = "Gut microbiome composition by Country and Condition",
  fname_base = file.path(OUTDIR, paste0("composition_Gut_Country_", tax_level))
)

# ---------------------- Plot 2: Project × Condition ---------------------- #
plot_composition(
  df = g,
  facet_x = "Project",
  facet_y = "Condition",
  title = "Gut microbiome composition by Project and Condition",
  fname_base = file.path(OUTDIR, paste0("composition_Gut_Project_", tax_level))
)

# ---------------------- Plot 3: Condition only ---------------------- #
facet_avg_global <- g %>%
  group_by(Condition, taxon_plot) %>%
  summarise(rel_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Condition) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
  ungroup()

p_global <- ggplot(facet_avg_global, aes(x = Condition, y = rel_abund, fill = taxon_plot)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  scale_fill_manual(values = pal, name = tax_level, drop = FALSE) +
  labs(
    title = "Overall Gut microbiome composition by Condition",
    x = "Condition",
    y = "Relative abundance"
  ) +
  theme_bw() +
  theme(
    panel.grid       = element_blank(),
    strip.text       = element_text(face = "bold", size = 13),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title.x     = element_text(face = "bold", size = 14),
    axis.title.y     = element_text(face = "bold", size = 14),
    axis.text.x      = element_text(face = "bold", size = 12),
    axis.text.y      = element_text(size = 11),
    legend.title     = element_text(face = "bold", size = 13),
    legend.text      = element_text(size = 11),
    legend.key.height = unit(0.6, "cm"),
    legend.key.width  = unit(0.5, "cm")
  ) +
  guides(fill = guide_legend(ncol = 1)) +
  coord_cartesian(ylim = c(0, 1))

print(p_global)

fname_global <- file.path(OUTDIR, paste0("composition_Gut_Global_", tax_level))
ggsave(paste0(fname_global, ".png"), p_global, width = 10, height = 7, dpi = 300)
ggsave(paste0(fname_global, ".svg"), p_global, width = 10, height = 7)
saveRDS(p_global, paste0(fname_global, ".rds"))
readr::write_csv(facet_avg_global, paste0(fname_global, "_aggregated.csv"))

message("✅ All plots saved in: ", OUTDIR)
