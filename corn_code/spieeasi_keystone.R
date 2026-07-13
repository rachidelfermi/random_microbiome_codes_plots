#!/usr/bin/env Rscript

############################################################

# CORN/WHEAT NETWORK – HARMALA STYLE (CLEAN)

############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(SpiecEasi)
  library(network)
  library(intergraph)
  library(ggnet)
  library(igraph)
  library(fs)
})

############################################################

# USER INPUT

############################################################
PLANT <- "Wheat"        # "Corn" or "Wheat"
TYPE  <- "Root"         # "Root" or "Rhizosphere"

DATASET  <- "16S"
base_path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat"

############################################################

# COLORS (same as Harmala)

############################################################
top_30_distinct <- c(
  "#E31A1C","#1F78B4","#FF7F00","#6A3D9A",
  "#1B9E77","#E7298A","#17BECF",
  "#666666","#F781BF","#A6CEE3",
  "#A6D854","#FDBF6F","#CAB2D6","#FB9A99",
  "#FFD92F","#7570B3"
)

############################################################

# LOAD

############################################################
ps_file <- file.path(base_path, DATASET,
                     ifelse(DATASET=="ITS","phyloseq_obj_its.rds","phyloseq_obj_16s.rds"))

ps <- readRDS(ps_file)

############################################################

# CLEAN METADATA

############################################################
meta <- data.frame(sample_data(ps))

meta$Plant <- ifelse(grepl("corn", tolower(meta$Plant)), "Corn",
                     ifelse(grepl("wheat", tolower(meta$Plant)), "Wheat", meta$Plant))

meta$Type <- ifelse(grepl("^root", tolower(meta$Type)), "Root",
                    ifelse(grepl("^rhizo", tolower(meta$Type)), "Rhizosphere", meta$Type))

sample_data(ps) <- meta

ps <- prune_samples(sample_sums(ps) > 200, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################

# SUBSET (HARMALA STYLE)

############################################################
cat("Running:", PLANT, TYPE, "\n")

ps <- subset_samples(ps, Plant == PLANT)
ps <- subset_samples(ps, Type  == TYPE)

ps <- prune_samples(sample_sums(ps) > 50, ps)
ps <- prune_taxa(taxa_sums(ps) > 10, ps)

cat("Samples:", nsamples(ps), "\n")
cat("Taxa:", ntaxa(ps), "\n")

############################################################

# OUTPUT

############################################################
netpath <- file.path(base_path,
                     "result_and_plot/network_corn_wheat",
                     paste0(PLANT, "_", TYPE))
dir_create(netpath)

############################################################

# CLEAN TAXONOMY

############################################################
tax_mat <- as.data.frame(tax_table(ps))

for(rank in c("Phylum","Family","Genus")){
  if(rank %in% colnames(tax_mat)){
    tax_mat[[rank]][is.na(tax_mat[[rank]]) | tax_mat[[rank]]==""] <- "Unassigned"
  }
}

tax_table(ps) <- tax_table(as.matrix(tax_mat))

############################################################

# COMPOSITIONAL

############################################################
physeq_obj <- microbiome::transform(ps, "compositional")

############################################################

# TOP ASVs

############################################################
number_of_asv <- 100
asv_table <- as.data.frame(otu_table(physeq_obj))
if(!taxa_are_rows(physeq_obj)) asv_table <- t(asv_table)

top_asvs <- names(sort(rowSums(asv_table), decreasing = TRUE))[1:number_of_asv]
physeq_top <- prune_taxa(top_asvs, physeq_obj)

############################################################

# SPIEC-EASI (CACHED)

############################################################
otu.c <- t(otu_table(physeq_top)@.Data)

net_file <- file.path(
  netpath,
  paste0("spiec_", DATASET, "_", PLANT, "_", TYPE, ".rds")
)
if (file.exists(net_file)) {
  cat("Loading existing network...\n")
  net.c <- readRDS(net_file)
} else {
  cat("Running SpiecEasi...\n")
  set.seed(123)
  net.c <- spiec.easi(
    otu.c,
    method = "mb",
    icov.select.params = list(rep.num = 300)
  )
  saveRDS(net.c, net_file)
}

############################################################

# GRAPH

############################################################
n.c <- symBeta(getOptBeta(net.c))
colnames(n.c) <- rownames(n.c) <- colnames(otu.c)

n.pos <- n.c
n.pos[n.pos < 0] <- 0

stool.ig <- graph_from_adjacency_matrix(
  n.pos,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)
E(stool.ig)$weight <- abs(E(stool.ig)$weight)

############################################################

# Zi-Pi

############################################################
modules <- igraph::cluster_fast_greedy(stool.ig)
V(stool.ig)$module <- membership(modules)

deg <- igraph::degree(stool.ig)

Zi <- rep(0, length(V(stool.ig)))
for(m in unique(V(stool.ig)$module)){
  idx <- which(V(stool.ig)$module == m)
  k <- deg[idx]
  Zi[idx] <- ifelse(sd(k)==0, 0, (k-mean(k))/sd(k))
}
V(stool.ig)$Zi <- Zi

Pi <- sapply(seq_along(V(stool.ig)), function(i){
  k_i <- igraph::degree(stool.ig, v=i)
  if(k_i==0) return(0)
  neigh <- igraph::neighbors(stool.ig, v=i)
  tab <- table(V(stool.ig)$module[neigh])
  1 - sum((tab/k_i)^2)
})
V(stool.ig)$Pi <- Pi

V(stool.ig)$role <- "Peripheral"
V(stool.ig)$role[Zi > 2.5 & Pi <= 0.62] <- "Module hub"
V(stool.ig)$role[Zi <= 2.5 & Pi > 0.62] <- "Connector"
V(stool.ig)$role[Zi > 2.5 & Pi > 0.62] <- "Network hub"

############################################################

# EXPORT TABLES

############################################################
zipi_df <- data.frame(
  ASV = V(stool.ig)$name,
  module = V(stool.ig)$module,
  degree = deg,
  Zi = Zi,
  Pi = Pi,
  role = V(stool.ig)$role
)

write.csv(zipi_df, file.path(netpath,"ZiPi_table.csv"), row.names=FALSE)

write.csv(as_data_frame(stool.ig, "edges"),
          file.path(netpath, "edges.csv"), row.names = FALSE)

############################################################

# NODE TABLE WITH TAXONOMY

############################################################
tax_df <- as.data.frame(tax_table(physeq_top))

node_df <- cbind(
  zipi_df,
  tax_df[match(zipi_df$ASV, rownames(tax_df)), ]
)

write.csv(node_df, file.path(netpath, "nodes_full.csv"), row.names = FALSE)

############################################################

# PLOT (UNCHANGED FROM HARMALA)

############################################################
plot_network_by_rank <- function(rank_name){
  
  ig_clean <- stool.ig
  igraph::vertex_attr(ig_clean) <- list(name = V(stool.ig)$name)
  
  stool.net <- intergraph::asNetwork(ig_clean)
  vertex_names <- network::get.vertex.attribute(stool.net, "vertex.names")
  
  tax_df <- as.data.frame(tax_table(physeq_top))
  rank_values <- tax_df[match(vertex_names, rownames(tax_df)), rank_name]
  rank_values[is.na(rank_values)] <- "Unassigned"
  
  top_taxa <- names(sort(table(rank_values), decreasing = TRUE))[1:30]
  rank_values[!rank_values %in% top_taxa] <- "Other"
  
  network::set.vertex.attribute(stool.net, rank_name, rank_values)
  
  roles <- V(stool.ig)$role[match(vertex_names, V(stool.ig)$name)]
  network::set.vertex.attribute(stool.net, "role", roles)
  
  labels <- ifelse(
    roles %in% c("Connector","Module hub","Network hub"),
    vertex_names,
    ""
  )
  
  phylum_levels <- unique(rank_values)
  
  phylum_colors <- setNames(
    rep(top_30_distinct, length.out = length(phylum_levels)),
    phylum_levels
  )
  
  shape_map <- c(
    "Peripheral"="circle",
    "Connector"="square",
    "Module hub"="triangle",
    "Network hub"="diamond"
  )
  
  p <- ggnet2(
    stool.net,
    node.color = rank_name,
    node.shape = "role",
    node.size  = 6,
    edge.color = "grey85",
    label      = labels,
    label.size = 3,
    color      = NA
  ) +
    scale_color_manual(values = phylum_colors) +
    scale_shape_manual(values = shape_map) +
    theme_void()
  
  ggsave(file.path(netpath, paste0("network_", rank_name, ".png")),
         p, width = 12, height = 10, dpi = 300)
  
  print(p)
}

############################################################

# RUN

############################################################
plot_network_by_rank("Phylum")

cat("DONE:", PLANT, TYPE, "\n")

