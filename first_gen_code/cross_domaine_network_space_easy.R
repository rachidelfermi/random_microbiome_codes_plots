############################################################
# Load required libraries
############################################################
library(phyloseq)
library(SpiecEasi)
library(igraph)
library(RColorBrewer)
library(ggraph)
library(ggplot2)
library(intergraph)
library(GGally)
library(microbiome)

############################################################
# 1. Data Preparation: Combine 16S and ITS OTU tables
############################################################
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat"
setwd(path)
list.files()
netpath <- file.path(path, "Cross_domaine_network/" )
dir_create(netpath)

type  <- "Rhizosphere"   # Rhizosphere or Root
plant <- "Wheat"         # Corn or Wheat

p16s <- readRDS("16S/phyloseq_obj_16s.rds")
pITS <- readRDS("ITS/phyloseq_obj_its.rds")

# Subset by plant and type
p16s <- subset_samples(p16s, Plant == plant)
pITS <- subset_samples(pITS, Plant == plant)

ps_16s_sub <- subset_samples(p16s, Type == "Roots")
ps_ITS_sub <- subset_samples(pITS, Type == "Roots")

ps_16s_sub <- prune_samples(sample_sums(ps_16s_sub) > 0, ps_16s_sub)
ps_ITS_sub <- prune_samples(sample_sums(ps_ITS_sub) > 0, ps_ITS_sub)

# ---- Transform to relative abundance ----
ps_16s_rel <- transform_sample_counts(ps_16s_sub, function(x) x / sum(x))
ps_ITS_rel <- transform_sample_counts(ps_ITS_sub, function(x) x / sum(x))


# ---- Filter ITS ----
detection_ITS <- 0.0001
prevalence_ITS <- 0.20
n_ITS <- nsamples(ps_ITS_rel)
min_prev_ITS <- ceiling(prevalence_ITS * n_ITS)

otu_ITS <- otu_table(ps_ITS_rel)
taxa_are_rows(ps_ITS_rel)
prev_ITS <- apply(otu_ITS, 1, function(x) sum(x > detection_ITS))
keep_ASVs_ITS <- names(prev_ITS[prev_ITS >= min_prev_ITS])
ps_ITS <- prune_taxa(keep_ASVs_ITS, ps_ITS_rel)

# ---- Filter 16S ----
detection_16s <- 0.001
prevalence_16s <- 0.25
n_16s <- nsamples(ps_16s_rel)
min_prev_16s <- ceiling(prevalence_16s * n_16s)

otu_16s <- otu_table(ps_16s_rel)
prev_16s <- apply(otu_16s, 1, function(x) sum(x > detection_16s))
keep_ASVs_16s <- names(prev_16s[prev_16s >= min_prev_16s])
ps_16s <- prune_taxa(keep_ASVs_16s, ps_16s_rel)

# ---- Prepare combined data ----
common_tax_cols <- intersect(colnames(tax_table(ps_16s)), colnames(tax_table(ps_ITS)))
tax_table(ps_16s) <- tax_table(ps_16s)[, common_tax_cols, drop = FALSE]
tax_table(ps_ITS) <- tax_table(ps_ITS)[, common_tax_cols, drop = FALSE]

common.samples <- intersect(colnames(as.matrix(otu_table(ps_ITS))), colnames(as.matrix(otu_table(ps_16s))))
ps_ITS <- prune_samples(sample_names(ps_ITS) %in% common.samples, ps_ITS)
ps_16s <- prune_samples(sample_names(ps_16s) %in% common.samples, ps_16s)

otumat1 <- as.matrix(otu_table(ps_16s))
otumat2 <- as.matrix(otu_table(ps_ITS))
otumat1 <- otumat1[, common.samples]
otumat2 <- otumat2[, common.samples]
combined_otumat <- rbind(otumat1, otumat2)

taxnames_16S <- taxa_names(ps_16s)
taxnames_ITS <- taxa_names(ps_ITS)
taxnames_all <- c(taxnames_16S, taxnames_ITS)

############################################################
# 2. Run SpiecEasi
############################################################
set.seed(123)
se.mb <- multi.spiec.easi(
  list(otumat1, otumat2),
  method = "mb",
  nlambda = 60,
  lambda.min.ratio = 1e-2,
  pulsar.params = list(
    thresh = 0.05,          # standard StARS threshold
    rep.num = 50          # robust stability
  )
)

saveRDS(se.mb, paste0(netpath,plant, "_", type, "_bact_fung_net_300_infu.c.rds"))
se.mb <- readRDS(paste0(netpath,plant, "_", type, "_bact_fung_net_300_infu.c.rds"))

beta_mat <- symBeta(getOptBeta(se.mb), mode = "maxabs")
beta_mat <- as.matrix(beta_mat)
rownames(beta_mat) <- colnames(beta_mat) <- taxnames_all
adjacency_matrix <- ifelse(beta_mat != 0, 1, 0)

############################################################
# 3. Construct igraph
############################################################
g <- graph_from_adjacency_matrix(beta_mat, mode = "undirected", weighted = TRUE, diag = FALSE)
E(g)$weight <- abs(E(g)$weight)
E(g)$weight[E(g)$weight <= 0] <- 0.00001

domain_vec <- c(rep("Bacteria", length(taxnames_16S)), rep("Fungi", length(taxnames_ITS)))
total_abundance <- rowSums(combined_otumat)
node_size <- log2(total_abundance + 1)

V(g)$domain <- domain_vec
V(g)$size <- node_size

genus_16S <- as.character(tax_table(ps_16s)[, "Genus"])[taxnames_16S]
genus_ITS <- as.character(tax_table(ps_ITS)[, "Genus"])[taxnames_ITS]
genus_all <- c(genus_16S, genus_ITS)
labels_vec <- ifelse(is.na(genus_all) | genus_all == "", taxnames_all, genus_all)
V(g)$name <- labels_vec

############################################################
# 4. Plot and Export
############################################################
domain_colors <- c("Bacteria" = "skyblue", "Fungi" = "orange")
V(g)$color <- domain_colors[V(g)$domain]

edge_domains <- ends(g, es = E(g), names = FALSE)
from_domains <- V(g)$domain[edge_domains[, 1]]
to_domains <- V(g)$domain[edge_domains[, 2]]
E(g)$interaction <- ifelse(from_domains == to_domains,
                           ifelse(from_domains == "Bacteria", "Bacteria-Bacteria", "Fungi-Fungi"),
                           "Cross-Domain")

interaction_colors <- c(
  "Bacteria-Bacteria" = "skyblue",
  "Fungi-Fungi" = "orange",
  "Cross-Domain" = "purple"
)

layout_fr <- layout_with_fr(g)

# === Plot 1 ===
p <- ggraph(g, layout = layout_fr) +
  geom_edge_link(aes(color = interaction, width = weight), alpha = 0.8) +
  geom_node_point(aes(color = domain), size = 5) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3, fontface = "bold") +
  scale_edge_color_manual(name = "Interaction Type", values = interaction_colors) +
  scale_color_manual(name = "Domain", values = domain_colors) +
  theme_void() +
  ggtitle("") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(paste0(netpath, plant, "_", type, "_cross_domain_network_with_taxa_names.jpeg"), plot = p,
       width = 12, height = 10, units = "in", dpi = 300)
saveRDS(p, paste0(netpath, plant, "_", type, "_cross_domain_network_with_taxa_names.rds"))

# === Plot 2 ===
p3 <- ggraph(g, layout = "fr") +
  geom_edge_link(aes(color = interaction), width = 0.8, alpha = 0.8) +
  geom_node_point(aes(color = domain), size = 5) +
  geom_node_text(aes(label = name), repel = TRUE, size = 4, fontface = "bold") +
  scale_edge_color_manual(name = "Interaction Type", values = interaction_colors) +
  scale_color_manual(name = "Domain", values = domain_colors) +
  theme_void() +
  ggtitle("") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(paste0(netpath, plant, "_", type, "_colored_cross_domain_network_ggplot.jpeg"), plot = p3,
       width = 12, height = 10, units = "in", dpi = 300)
saveRDS(p3, paste0(netpath, plant, "_", type, "_colored_cross_domain_network_ggplot.rds"))

