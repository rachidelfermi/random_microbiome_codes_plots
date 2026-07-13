#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(microbiome)
  library(dplyr)
  library(tidyr)
  library(fs)
  library(forcats)
})

# ---------------------- User Parameters ---------------------- #
path       <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
ps_file    <- "phyloseq_obj_its.rds"
tax_level  <- "Genus"       # e.g., "Phylum","Class","Order","Family","Genus","Species"
TOP_N      <- 19             # number of most abundant taxa to show
PLANT_KEEP <- c("Corn","Wheat")   # subset or set to NULL to keep all
TYPE_LEVELS   <- c("Root","Rhizosphere")
TREAT_LEVELS  <- c("T1","T2","T3","T4","T5")

# Output folder
outdir <- file.path(path, "result_and_plot", "Base_diversity", "composition_plot_3level")
fs::dir_create(outdir)

# ---------------------- Load phyloseq ---------------------- #
setwd(path)
ps <- readRDS(ps_file)
ps <- prune_samples(sample_sums(ps) > 200, ps)

# Harmonize metadata labels
sd <- sample_data(ps) %>% data.frame()
sd$Plant     <- ifelse(grepl("^corn$",  sd$Plant,  TRUE, ignore.case=TRUE), "Corn",
                       ifelse(grepl("^wheat$", sd$Plant,  TRUE, ignore.case=TRUE), "Wheat", as.character(sd$Plant)))
sd$Type      <- ifelse(grepl("^root",   sd$Type,   TRUE, ignore.case=TRUE), "Root",
                       ifelse(grepl("^rhizo",  sd$Type,   TRUE, ignore.case=TRUE), "Rhizosphere", as.character(sd$Type)))
sd$Treatment <- toupper(as.character(sd$Treatment))
sample_data(ps) <- sample_data(sd)

# Optional subset of plants
if (!is.null(PLANT_KEEP)) {
  ps <- subset_samples(ps, Plant %in% PLANT_KEEP)
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
}

# ------------------ Compositional + Taxa agglomeration ------------------ #
ps_rel <- microbiome::transform(ps, "compositional")          # per-sample relative abundance
ps_glm <- tax_glom(ps_rel, taxrank = tax_level, NArm = TRUE)  # aggregate to chosen rank

# Melt to long table
g <- psmelt(ps_glm) %>%
  as_tibble() %>%
  mutate(
    Plant     = factor(Plant, levels = c("Corn","Wheat")),
    Type      = factor(Type,  levels = TYPE_LEVELS),
    Treatment = factor(toupper(as.character(Treatment)), levels = TREAT_LEVELS),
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

# ------------------ Average within Plant × Type × Treatment ------------------ #
facet_avg <- g %>%
  group_by(Plant, Type, Treatment, taxon_plot) %>%
  summarise(rel_abund = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Plant, Type, Treatment) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%  # re-scale to 1 within each panel/x
  ungroup()

# ------------------ Palette ------------------ #
# nice, reproducible set (expand as needed)
base_cols <- c(
  "#024CAA","#F95454","#347928","#984EA3","#FF7F00","#FFFF33","#A65628","#F781BF",
  "#5C9599","#66C2A5","#8DA0CB","#E78AC3","#A6D854","#6A3D9A","#E5C494","#1F78B4",
  "#FC8D62","#66C2A5","#E41A1C","#999999","#B3B3B3","#8C8C8C"
)
pal <- setNames(rep(base_cols, length.out = length(levels(facet_avg$taxon_plot))),
                levels(facet_avg$taxon_plot))
pal["Others"] <- "#CCCCCC"

# ------------------ Plot (3-level) ------------------ #
p <- ggplot(facet_avg, aes(x = Treatment, y = rel_abund, fill = taxon_plot)) +
  geom_bar(stat = "identity", width = 0.9) +
  facet_grid(Type ~ Plant, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, name = tax_level, drop = FALSE) +
  labs(title = paste0(" "),
       x = NULL, y = "Relative abundance") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold", size = 13),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(face = "bold", size = 13),
    axis.text  = element_text(size = 11),
    legend.title = element_text(face = "bold"),
    legend.key.height = unit(0.5, "cm")
  ) +
  guides(fill = guide_legend(ncol = 1)) +
  coord_cartesian(ylim = c(0, 1))

print(p)

# ------------------ Save ------------------ #
fname_base <- file.path(outdir, paste0("comp_3level_", tax_level))
ggsave(paste0(fname_base, ".png"), p, width = 12, height = 8, dpi = 300)
ggsave(paste0(fname_base, ".svg"), p, width = 12, height = 8)
saveRDS(p, paste0(fname_base, ".rds"))

# Also save the aggregated table used to draw
readr::write_csv(facet_avg, paste0(fname_base, "_aggregated.csv"))

message("Saved to: ", outdir)
