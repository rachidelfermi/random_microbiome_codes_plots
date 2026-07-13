# Load libraries
library(microeco)
library(phyloseq)
library(file2meco)
library(magrittr)
library(ggplot2)
library(aplot)
library(fs)

path <- "/home/bio/Genomics/dada2_github/bulbul/results/new_16s"
setwd(path)

ps <- readRDS("physeq_obj_16S.rds")

ps <- prune_samples(sample_sums(ps) > 0, ps) # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)

microecopath <- file.path(path, "output_stat_rev2_heatmap")
dir_create(microecopath)

# Set method (can be "Roots", "Shoots", etc.)
methode <- "Rhizosphere"

# Subset phyloseq object by Type
sample_data(ps)$Group <- sample_data(ps)$Type
#ps <- subset_samples(ps, Type == methode)

# Convert to microeco object
mt <- phyloseq2meco(ps)

# 2. Deep copy it so the original is preserved
mt_rarefied <- mt

# 3. Rarefy the OTU table
# otu <- t(mt$otu_table)  # samples x taxa
# otu_rare <- rrarefy(otu, sample = min(rowSums(otu)))
# otu_rare <- t(otu_rare)  # back to taxa x samples

# # 4. Replace OTU table
# mt_rarefied$otu_table <- otu_rare

# 5. Recalculate beta diversity
mt_rarefied$cal_betadiv(measure = "bray")

# Helper function to save plots
save_plot_all <- function(plot, name, width = 8, height = 6, dpi = 300) {
  print(plot)
  # ggsave(file.path(microecopath, paste0(methode, "_", name, ".svg")), plot, width = width, height = height)
  # ggsave(file.path(microecopath, paste0(methode, "_", name, ".jpeg")), plot, width = width, height = height, dpi = dpi)
  # saveRDS(plot, file = file.path(microecopath, paste0(methode, "_", name, ".rds")))
}

# Genus heatmap
heat <- trans_abund$new(dataset = mt, taxrank = "Genus", ntaxa = 40)
heat_plot <- heat$plot_heatmap(facet = "Group", xtext_keep = FALSE, withmargin = FALSE, plot_breaks = c(0.01, 0.1, 1, 10)) +
  theme(axis.text.y = element_text(face = 'italic'))
save_plot_all(heat_plot, "heatmap_taxa")
## ======================================================
## SAVE DATA USED FOR HEATMAP (REVIEWER FILES)
## ======================================================

heat_plot_data <- heat$data_abund %>%
  as.data.frame() %>%
  dplyr::select(
    Taxonomy,
    Sample,
    Abundance,        # value used for coloring
    all_mean_abund,   # value used for ordering
    Type,
    Type,
    Treatment,
    Cultivar,
    Environment
  ) %>%
  dplyr::arrange(desc(all_mean_abund), Taxonomy, Sample)

write.csv(
  heat_plot_data,
  file = file.path(microecopath,
                   "heatmap_plot_data_per_sample_ordered.csv"),
  row.names = FALSE
)
