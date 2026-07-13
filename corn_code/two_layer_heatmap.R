#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(RColorBrewer)
  library(reshape2)
  library(aplot)
  library(ggtree)
  library(fs)
  library(ggClusterNet)
  library(dplyr)
  library(tibble)
})

# ---------------- paths & input ----------------
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S"
setwd(path)
ps <- base::readRDS("phyloseq_obj_16s.rds")

# Keep your 'Group' as Plant (legend colors)
sample_data(ps)$Group <- sample_data(ps)$Plant

group  <- "Plant"
method <- "Wheat"
heattemp <- file.path(path, "result_and_plot","heapmap_boplot")
heatpath <- file.path(heattemp,"heapmap_",method)
fs::dir_create(heatpath)

# ---------------- prep (your pipeline) ----------------
ps <- prune_samples(sample_sums(ps) > 10, ps)
map <- phyloseq::sample_data(ps); map$ID <- row.names(map); phyloseq::sample_data(ps) <- map
j <- 6

ps_tem <- ps %>% 
  ggClusterNet::scale_micro(method = "TMM") %>%
  ggClusterNet::tax_glom_wt(ranks = j)

rowSD <- function(x) apply(x,1, sd)
rowCV <- function(x) rowSD(x)/rowMeans(x)

id <- ps %>% 
  ggClusterNet::scale_micro(method = "TMM") %>%
  ggClusterNet::tax_glom_wt(ranks = j) %>%
  ggClusterNet::filter_OTU_ps(100) %>%
  ggClusterNet::vegan_otu() %>%
  t() %>% as.data.frame() %>% rowCV %>%
  sort(decreasing = TRUE) %>%
  head(30) %>%
  names()

ps_rela   <- ps_tem
heatnum   <- 30
label     <- TRUE
col_cluster <- TRUE
row_cluster <- TRUE

map <- phyloseq::sample_data(ps_rela); map$ID <- row.names(map); phyloseq::sample_data(ps_rela) <- map
otu <- as.data.frame(t(ggClusterNet::vegan_otu(ps_rela)))
otu <- as.matrix(otu[id,])
ps_heatm <- phyloseq::phyloseq(
  phyloseq::otu_table(otu, taxa_are_rows = TRUE),
  phyloseq::tax_table(ps_rela),
  phyloseq::sample_data(ps_rela)
)

# ============================ KEEP SAMPLES; add Plant + Type + Treatment bands ============================
datah <- as.data.frame(t(ggClusterNet::vegan_otu(ps_heatm)))
tax   <- as.data.frame(ggClusterNet::vegan_tax(ps_heatm))

otutaxh <- cbind(datah, tax)
otutaxh$id <- paste(row.names(otutaxh), otutaxh$Phylum, sep = "_")
row.names(otutaxh) <- otutaxh$id

# Use exactly the sample names that exist in ps_heatm
samps <- phyloseq::sample_names(ps_heatm)

# Build the data with per-sample columns (NO averaging)
data <- otutaxh[, c("id", samps)]
row.names(data) <- data$id

# ---- Order samples: Plant -> Type -> Treatment -> ID ----
map_order <- phyloseq::sample_data(ps_heatm) %>% as.data.frame()
map_order$ID <- rownames(map_order)  # avoid duplicate name issue

# normalize Type spellings
map_order$Type <- as.character(map_order$Type); map_order$Type <- trimws(map_order$Type)
map_order$Type[map_order$Type %in% c("Root","Roots","root","roots")] <- "Root"
map_order$Type[map_order$Type %in% c("Rhizo","Rhizosphere","rhizo","rhizosphere","Rizo","Rizhosphere")] <- "Rhizosphere"

# normalize Treatment labels -> T1..T5
map_order$Treatment <- as.character(map_order$Treatment)
map_order$Treatment <- toupper(trimws(map_order$Treatment))
map_order$Treatment <- gsub("\\s+", "", map_order$Treatment)  # remove spaces
# keep only known T1..T5 levels (others will appear as NA)
t_levels <- paste0("T", 1:5)
map_order$Treatment[!(map_order$Treatment %in% t_levels)] <- NA

# set factor orders & arrange
map_order$Plant     <- factor(map_order$Plant,     levels = c("Corn","Wheat"))
map_order$Type      <- factor(map_order$Type,      levels = c("Root","Rhizosphere"))
map_order$Treatment <- factor(map_order$Treatment, levels = t_levels)  # unused levels OK
map_order <- map_order[order(map_order$Plant, map_order$Type, map_order$Treatment, map_order$ID), , drop = FALSE]

# ---- Right-side bar (mean across samples) ----
rig <- data[, samps, drop = FALSE] %>% as.matrix() %>% rowMeans() %>% as.data.frame()
colnames(rig) <- "MeanAbundance"
rig$id <- row.names(rig)
rig <- rig %>% dplyr::arrange(MeanAbundance)
rig$id <- factor(rig$id, levels = rig$id)
p_rig <- ggplot(rig) +
  geom_bar(aes(y = id, x = MeanAbundance), fill = "#A54657", stat = "identity") +
  theme_void()

# ---- Z-score across samples (your visual style) ----
tem <- data[, samps, drop = FALSE] %>% as.matrix()
tem <- scale(t(tem)) %>% t() %>% as.data.frame()
data[, samps] <- tem

# matrix for clustering / plots (taxa x samples)
mat <- data[, samps, drop = FALSE]

if (col_cluster) {
  clust <- hclust(dist(mat %>% as.matrix()))  # taxa clustering
  ggtree_plot <- ggtree::ggtree(clust)
}
if (row_cluster) {
  v_clust <- hclust(dist(t(mat %>% as.matrix())))  # sample clustering
  ggtree_plot_col <- ggtree::ggtree(v_clust) + ggtree::layout_dendrogram()
}

# ---- Three top color bands: bottom = Treatment, middle = Type, top = Plant ----
labels_treat <- ggplot(map_order, aes(x = ID, y = 1, fill = Treatment)) +
  geom_tile() +
  scale_fill_brewer(palette = 'Set3', na.translate = FALSE, name = "Treatment") +
  theme_void()

labels_type <- ggplot(map_order, aes(x = ID, y = 1, fill = Type)) +
  geom_tile() +
  scale_fill_brewer(palette = 'Set2', name = "Type") +
  theme_void()

labels_plant <- ggplot(map_order, aes(x = ID, y = 1, fill = Plant)) +
  geom_tile() +
  scale_fill_brewer(palette = 'Set1', name = "Plant") +
  theme_void()

# long format & fixed order of samples on x-axis
pcm <- reshape2::melt(data, id = c("id"))
pcm$variable <- factor(pcm$variable, levels = map_order$ID)
pcm$id <- factor(pcm$id, levels = rig$id)

# ---------------- plots (unchanged style) ----------------
p1 <- ggplot(pcm, aes(y = id, x = variable)) + 
  geom_tile(aes(size = value, fill = value)) +
  scale_size_continuous(limits = c(0.000001, 100), range = c(2,25), breaks = c(0.1,0.5,1)) +
  labs(y = "", x = "", size = "Relative Abundance (%)", fill = "") +
  scale_x_discrete(limits = rev(levels(pcm$variable))) +
  scale_y_discrete(position = "right") +
  scale_fill_gradientn(colours = colorRampPalette(RColorBrewer::brewer.pal(11,"Spectral")[11:1])(60)) +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(colour = "black", angle = 90))

p2 <- ggplot(pcm, aes(y = id, x = variable)) + 
  geom_point(aes(size = value, fill = value), alpha = 0.75, shape = 21) +
  scale_size_continuous(limits = c(0.000001, 100), range = c(2,25), breaks = c(0.1,0.5,1)) +
  labs(y = "", x = "", size = "Relative Abundance (%)", fill = "") +
  scale_x_discrete(limits = rev(levels(pcm$variable))) +
  scale_y_discrete(position = "right") +
  scale_fill_gradientn(colours = colorRampPalette(RColorBrewer::brewer.pal(11,"Spectral")[11:1])(60)) +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(colour = "black", angle = 90))

# assemble like your layout
p1 <- p1 %>% aplot::insert_right(p_rig, width=.2)
p2 <- p2 %>% aplot::insert_right(p_rig, width=.2)

if (col_cluster) {
  p1 <- p1 %>% aplot::insert_left(ggtree_plot, width=.2)
  p2 <- p2 %>% aplot::insert_left(ggtree_plot, width=.2)
}
if (row_cluster) {
  # insert in bottom-to-top order so it renders Treatment (nearest plot), then Type, then Plant (top)
  p1 <- p1 %>% aplot::insert_top(labels_treat,  height=.03)
  p1 <- p1 %>% aplot::insert_top(labels_type,   height=.03)
  p1 <- p1 %>% aplot::insert_top(labels_plant,  height=.03)
  
  p2 <- p2 %>% aplot::insert_top(labels_treat,  height=.03)
  p2 <- p2 %>% aplot::insert_top(labels_type,   height=.03)
  p2 <- p2 %>% aplot::insert_top(labels_plant,  height=.03)
}

if (label) {
  # dendrogram on the very top (keeps your bracket)
  p1 <- p1 %>% aplot::insert_top(ggtree_plot_col, height=.10)
  p2 <- p2 %>% aplot::insert_top(ggtree_plot_col, height=.10)
}

# ---------------- save (same names/paths) ----------------
filename_rds2 <- paste0(heatpath, "/", j, "_", method, "_", group, "_Topggbubble.rds")
saveRDS(p2, file = filename_rds2)

filename_png1 <- paste0(heatpath, "/", j, "_", method, "_", group, "_Topggheatmap.png")
ggsave(filename_png1, p1, width = 16, height = (6 + heatnum/10))

filename_rds1 <- paste0(heatpath, "/", j, "_", method, "_", group, "_Topggheatmap.rds")
saveRDS(p1, file = filename_rds1)

filename_png2 <- paste0(heatpath, "/", j, "_", method, "_", group, "_Topggbubble.png")
ggsave(filename_png2, p2, width = 16, height = (6 + heatnum/10))
