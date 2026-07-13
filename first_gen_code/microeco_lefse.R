library(microeco)
library(phyloseq)
library(file2meco)
library(magrittr)
library(ggplot2)
library(aplot)

# Set paths
# 2. Set working directory and load data
path<-"/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_16s.rds")
ps <- prune_samples(sample_sums(ps) > 200, ps)
mercoecopath <- file.path(path, "result_and_plot", "microeco_lesfe")
fs::dir_create(mercoecopath)
setwd(path)

# Load data
physeq_obj <- ps
sample_data(physeq_obj)$Group <- sample_data(physeq_obj)$Plant
col_factor <- "Plant"

# Subset samples
ps <- physeq_obj
#ps <- subset_samples(physeq_obj, Type == col_factor)

mt <- phyloseq2meco(ps)

# Helper to prepend col_factor to filenames
make_filename <- function(prefix, ext = "png") {
  paste0(prefix, "_", col_factor, ".", ext)
}

#---------------- LEfSe ----------------#
t1 <- trans_diff$new(dataset = mt, method = "lefse", group = "Plant", alpha = 0.01)

g <- t1$plot_diff_bar(threshold = 3)
ggsave(file.path(mercoecopath, make_filename("diff_lefse_LDA_bar")), g, width = 8, height = 7)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_lefse_LDA_bar", "csv")), row.names = FALSE)

g <- t1$plot_diff_abund(use_number = 1:20, fill = "Plant", alpha = 0.8, add_sig = TRUE)
ggsave(file.path(mercoecopath, make_filename("diff_lefse_Top20_abundance")), g, width = 10, height = 9)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_lefse_Top20_abundance", "csv")), row.names = FALSE)

g <- t1$plot_diff_cladogram(use_taxa_num = 200, use_feature_num = 50, clade_label_level = 5)
ggsave(file.path(mercoecopath, make_filename("diff_lefse_cladogram")), g, width = 15, height = 10)

#---------------- Random Forest ----------------#
t1 <- trans_diff$new(dataset = mt, method = "rf", group = "Group", taxa_level = "Genus")

g1 <- t1$plot_diff_bar(use_number = 1:20) + theme(legend.position = "none")
g2 <- t1$plot_diff_abund(select_taxa = t1$plot_diff_bar_taxa, plot_type = "barerrorbar", add_sig = FALSE) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.border = element_blank())
p <- g1 %>% insert_right(g2)

ggsave(file.path(mercoecopath, make_filename("diff_rf_combined_bar_abund")), p, width = 12, height = 6)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_rf_result", "csv")), row.names = FALSE)

#---------------- Wilcoxon ----------------#
t1 <- trans_diff$new(dataset = mt, method = "wilcox", group = "Group", taxa_level = "Genus", filter_thres = 0.001)
t1$res_diff %<>% subset(Significance %in% "***")

g <- t1$plot_diff_abund()
ggsave(file.path(mercoecopath, make_filename("diff_wilcox_Significant_abundance")), g, width = 10, height = 6)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_wilcox_Significant_abundance", "csv")), row.names = FALSE)

#---------------- ANOVA Genus ----------------#
t1 <- trans_diff$new(dataset = mt, method = "anova", group = "Group", taxa_level = "Genus", filter_thres = 0.001)

g <- t1$plot_diff_abund(plot_type = "barerrorbar", coord_flip = FALSE, errorbar_addpoint = FALSE)
ggsave(file.path(mercoecopath, make_filename("diff_anova_Genus_abundance")), g, width = 10, height = 6)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_anova_Genus_abundance", "csv")), row.names = FALSE)

#---------------- Metastat ----------------#
t1 <- trans_diff$new(dataset = mt, method = "metastat", group = "Group", taxa_level = "Genus")

g <- t1$plot_diff_abund(use_number = 1:20)
ggsave(file.path(mercoecopath, make_filename("diff_metastat_Top20_abundance")), g, width = 10, height = 6)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_metastat_Top20_abundance", "csv")), row.names = FALSE)

#---------------- Kruskal-Wallis ----------------#
t1 <- trans_diff$new(dataset = mt, method = "KW", group = "Group", taxa_level = "all", filter_thres = 0.001)

g <- t1$plot_diff_abund(use_number = 1:20)
ggsave(file.path(mercoecopath, make_filename("diff_KW_Top20_abundance")), g, width = 10, height = 6)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_KW_Top20_abundance", "csv")), row.names = FALSE)

#---------------- KW with Dunn ----------------#
t1 <- trans_diff$new(dataset = mt, method = "KW_dunn", group = "Group", taxa_level = "Genus", filter_thres = 0.0001)

g <- t1$plot_diff_abund(use_number = 1:10, add_sig = TRUE)
ggsave(file.path(mercoecopath, make_filename("diff_KW_dunn_Top10_sig_abundance")), g, width = 10, height = 6)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_KW_dunn_Top10_sig_abundance", "csv")), row.names = FALSE)

#---------------- T-test ----------------#
t1 <- trans_diff$new(dataset = mt, method = "t.test", group = "Group", taxa_level = "all", filter_thres = 0.001)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_ttest_result", "csv")), row.names = FALSE)

#---------------- ANOVA Phylum ----------------#
t1 <- trans_diff$new(dataset = mt, method = "anova", group = "Group", taxa_level = "Phylum", filter_thres = 0.001)
write.csv(t1$res_diff, file.path(mercoecopath, make_filename("diff_anova_phylum_result", "csv")), row.names = FALSE)
