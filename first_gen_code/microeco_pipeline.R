# Load libraries
library(microeco)
library(phyloseq)
library(file2meco)
library(magrittr)
library(ggplot2)
library(aplot)
library(fs)

# Set paths
path<-"/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_16s.rds")
ps <- prune_samples(sample_sums(ps) > 200, ps) # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)

microecopath <- file.path(path, "result_and_plot", "microeco")
dir_create(microecopath)

# Set method (can be "Roots", "Shoots", etc.)
methode <- "_"

# Subset phyloseq object by Type
sample_data(ps)$Group <- sample_data(ps)$Plant
#ps <- subset_samples(ps, Type == methode)

# Convert to microeco object
mt <- phyloseq2meco(ps)

# 2. Deep copy it so the original is preserved
mt_rarefied <- mt

# 3. Rarefy the OTU table
otu <- t(mt$otu_table)  # samples x taxa
otu_rare <- rrarefy(otu, sample = min(rowSums(otu)))
otu_rare <- t(otu_rare)  # back to taxa x samples

# 4. Replace OTU table
mt_rarefied$otu_table <- otu_rare

# 5. Recalculate beta diversity
mt_rarefied$cal_betadiv(measure = "bray")

# Helper function to save plots
save_plot_all <- function(plot, name, width = 8, height = 6, dpi = 300) {
  ggsave(file.path(microecopath, paste0(methode, "_", name, ".svg")), plot, width = width, height = height)
  ggsave(file.path(microecopath, paste0(methode, "_", name, ".jpeg")), plot, width = width, height = height, dpi = dpi)
  saveRDS(plot, file = file.path(microecopath, paste0(methode, "_", name, ".rds")))
}

# Phylum barplot
bar <- trans_abund$new(dataset = mt, taxrank = "Genus", ntaxa = 30, groupmean = "Group")
bar_plot <- bar$plot_bar(others_color = "grey70", legend_text_italic = FALSE) +
  theme_classic() + theme(axis.title.y = element_text(size = 18))
save_plot_all(bar_plot, "barplot_taxa")

# Class boxplot
box <- trans_abund$new(dataset = mt, taxrank = "Genus", ntaxa = 20)
box_plot <- box$plot_box(group = "Group", xtext_angle = 30)
save_plot_all(box_plot, "boxplot_taxa")

# Genus heatmap
heat <- trans_abund$new(dataset = mt, taxrank = "Genus", ntaxa = 40)
heat_plot <- heat$plot_heatmap(facet = "Group", xtext_keep = FALSE, withmargin = FALSE, plot_breaks = c(0.01, 0.1, 1, 10)) +
  theme(axis.text.y = element_text(face = 'italic'))
save_plot_all(heat_plot, "heatmap_taxa")

# Venn diagrams
venn1 <- trans_venn$new(mt_rarefied$merge_samples("Group"))
plot1 <- venn1$plot_venn()
save_plot_all(plot1, "venn_diagram")

venn2 <- trans_venn$new(mt_rarefied$merge_samples("Group"), ratio = "seqratio")
plot2 <- venn2$plot_venn()
save_plot_all(plot2, "venn_diagram_ratio", width = 12, height = 10)

# Alpha diversity - Chao1
alpha <- trans_alpha$new(dataset = mt_rarefied, group = "Group")
alpha$cal_diff(method = "anova")
alpha_plot <- alpha$plot_alpha(measure = "Chao1", add = "dotplot", xtext_size = 15)
save_plot_all(alpha_plot, "alpha_Chao1")

# Beta diversity - PCoA
beta1 <- trans_beta$new(dataset = mt_rarefied, group = "Group", measure = "bray")
beta1$cal_ordination(method = "PCoA")
pcoa_plot <- beta1$plot_ordination(plot_color = "Group", plot_shape = "Group", plot_type = c("point", "ellipse")
                                   , add_sample_label = "GroupCode")
save_plot_all(pcoa_plot, "ordination_PCoA")

pcoa_plot <- beta1$plot_ordination(plot_color = "Group", plot_shape = "Group", plot_type = c("point", "ellipse")
                                   )
save_plot_all(pcoa_plot, "ordination_PCoA_no_sampleid")



# PCA and DCA ordinations on genus-level data
tmp <- mt_rarefied$merge_taxa(taxa = "Genus")
tmp$tax_table %<>% .[.$Genus != "g__", ]
tmp$tidy_dataset()
rownames(tmp$otu_table) <- tmp$tax_table[rownames(tmp$otu_table), "Genus"]
rownames(tmp$tax_table) <- tmp$tax_table[, "Genus"]

beta2 <- trans_beta$new(dataset = tmp)
beta2$cal_ordination(method = "PCA")
pca_plot <- beta2$plot_ordination(plot_color = "Group", loading_arrow = TRUE, loading_text_italic = TRUE)
save_plot_all(pca_plot, "ordination_PCA")

beta2$cal_ordination(method = "DCA")
dca_plot <- beta2$plot_ordination(plot_color = "Group", loading_arrow = TRUE, loading_text_italic = TRUE)
save_plot_all(dca_plot, "ordination_DCA")



# Group distance within and between
beta3 <- trans_beta$new(dataset = mt_rarefied, group = "Group", measure = "bray")
beta3$cal_group_distance(within_group = TRUE)
beta3$cal_group_distance_diff(method = "wilcox")
group_dist_within <- beta3$plot_group_distance(add = "mean")
save_plot_all(group_dist_within, "group_distance_within")

beta3$cal_group_distance(within_group = FALSE)
beta3$cal_group_distance_diff(method = "wilcox")
group_dist_between <- beta3$plot_group_distance(plot_type = "ggviolin", add = "mean_se")
save_plot_all(group_dist_between, "group_distance_between")

# Clustering
subset_tmp <- clone(mt_rarefied)
subset_tmp$sample_table %<>% subset(Group %in% c("CW", "TW"))
subset_tmp$otu_table <- subset_tmp$otu_table[, rownames(subset_tmp$sample_table), drop = FALSE]
subset_tmp$tidy_dataset()
beta4 <- trans_beta$new(dataset = subset_tmp, group = "Group")
cluster_plot <- beta4$plot_clustering(group = "Type", replace_name = c("Type"))
save_plot_all(cluster_plot, "clustering")

# Differential abundance (LEfSe)
diff <- trans_diff$new(dataset = mt, method = "lefse", group = "Group", alpha = 0.05, lefse_subgroup = NULL, p_adjust_method = "none")
diff_bar <- diff$plot_diff_bar(threshold = 3)
save_plot_all(diff_bar, "diff_barplot")

diff$plot_diff_cladogram(use_taxa_num = 200, use_feature_num = 50)
##################################################################################
# create trans_beta object
# For PCoA and NMDS, measure parameter must be provided.
# measure parameter should be either one of names(mt_rarefied$beta_diversity) or a customized symmetric matrix
t1 <- trans_beta$new(dataset = mt_rarefied, group = "Group", measure = "bray")
t1$cal_ordination(method = "PCoA")
# t1$res_ordination is the ordination result list
class(t1$res_ordination)
# plot the PCoA result with confidence ellipse

