#!/usr/bin/env Rscript

# ===========================
# NETWORK — SPIEC-EASI + ZiPi
# per Species × sample_type
# ===========================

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

#---------------------- COLORS ----------------------#
top_30_distinct <- c(
  "#E31A1C","#1F78B4","#FF7F00","#6A3D9A",
  "#1B9E77","#E7298A","#17BECF",
  "#666666","#F781BF","#A6CEE3",
  "#A6D854","#FDBF6F","#CAB2D6","#FB9A99",
  "#FFD92F","#7570B3"
)

#---------------------- PATH ----------------------#
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisia microbiome analysis_ITS"
outpath <- file.path(path, "result_and_plot", "network_by_species")
dir_create(outpath)
setwd(path)

#---------------------- LOAD ----------------------#
ps <- readRDS("phyloseq_ITS.rds")

#---------------------- CLEAN ----------------------#
ps <- prune_samples(sample_sums(ps) > 0, ps)
meta <- data.frame(sample_data(ps))

#---------------------- VALID GROUPS (n > 1) ----------------------#
valid_groups <- meta %>%
  group_by(species, sample_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

species_list <- unique(valid_groups$species)

#==========================
# LOOP PER SPECIES
#==========================
for(sp in species_list){
  
  cat("\nProcessing species:", sp, "\n")
  
  sp_clean <- gsub(" ", "_", sp)
  sp_dir <- file.path(outpath, sp_clean)
  dir_create(sp_dir)
  
  # subset species
  ps_sp <- subset_samples(ps, species == sp)
  
  # keep only valid sample_types
  valid_st <- valid_groups %>%
    filter(species == sp) %>%
    pull(sample_type)
  
  ps_sp <- subset_samples(ps_sp, sample_type %in% valid_st)
  
  ps_sp <- prune_samples(sample_sums(ps_sp) > 500, ps_sp)
  ps_sp <- prune_taxa(taxa_sums(ps_sp) > 10, ps_sp)
  
  if(nsamples(ps_sp) < 3){
    cat("Skipping (too few samples for network)\n")
    next
  }
  
  #---------------------- TAX CLEAN ----------------------#
  tax_mat <- as.data.frame(tax_table(ps_sp))
  
  for(rank in c("Phylum","Family","Genus")){
    tax_mat[[rank]][is.na(tax_mat[[rank]]) | tax_mat[[rank]] == ""] <- "Unassigned"
  }
  
  tax_table(ps_sp) <- tax_table(as.matrix(tax_mat))
  
  #---------------------- COMPOSITION ----------------------#
  physeq_obj <- microbiome::transform(ps_sp, "compositional")
  
  #---------------------- TOP ASVs ----------------------#
  number_of_asv <- 100
  asv_table <- as.data.frame(otu_table(physeq_obj))
  if(!taxa_are_rows(physeq_obj)) asv_table <- t(asv_table)
  
  top_asvs <- names(sort(rowSums(asv_table), decreasing = TRUE))[1:number_of_asv]
  physeq_top <- prune_taxa(top_asvs, physeq_obj)
  
  #---------------------- SPIEC-EASI ----------------------#
  otu.c <- t(otu_table(physeq_top)@.Data)
  
  net.c <- spiec.easi(
    otu.c,
    method = "mb",
    icov.select.params = list(rep.num = 100)
  )
  
  #---------------------- GRAPH ----------------------#
  n.c <- symBeta(getOptBeta(net.c))
  colnames(n.c) <- rownames(n.c) <- colnames(otu.c)
  
  stool.ig <- graph_from_adjacency_matrix(
    n.c,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )
  
  E(stool.ig)$weight <- abs(E(stool.ig)$weight)
  
  #---------------------- Zi-Pi ----------------------#
  modules <- cluster_fast_greedy(stool.ig)
  V(stool.ig)$module <- membership(modules)
  
  deg <- degree(stool.ig)
  
  Zi <- rep(0, length(V(stool.ig)))
  for(m in unique(V(stool.ig)$module)){
    idx <- which(V(stool.ig)$module == m)
    k <- deg[idx]
    Zi[idx] <- ifelse(sd(k)==0, 0, (k-mean(k))/sd(k))
  }
  
  Pi <- sapply(seq_along(V(stool.ig)), function(i){
    k_i <- degree(stool.ig, v=i)
    if(k_i==0) return(0)
    neigh <- neighbors(stool.ig, v=i)
    tab <- table(V(stool.ig)$module[neigh])
    1 - sum((tab/k_i)^2)
  })
  
  V(stool.ig)$Zi <- Zi
  V(stool.ig)$Pi <- Pi
  
  V(stool.ig)$role <- "Peripheral"
  V(stool.ig)$role[Zi > 2.5 & Pi <= 0.62] <- "Module hub"
  V(stool.ig)$role[Zi <= 2.5 & Pi > 0.62] <- "Connector"
  V(stool.ig)$role[Zi > 2.5 & Pi > 0.62] <- "Network hub"
  
  #---------------------- EXPORT ----------------------#
  net_dir <- file.path(sp_dir, "network")
  dir_create(net_dir)
  
  write.csv(as_data_frame(stool.ig, what="edges"),
            file.path(net_dir, "edges.csv"), row.names=FALSE)
  
  write.csv(as.matrix(as_adjacency_matrix(stool.ig, attr="weight")),
            file.path(net_dir, "adjacency_matrix.csv"))
  
  write.csv(data.frame(
    ASV = V(stool.ig)$name,
    module = V(stool.ig)$module,
    degree = deg,
    Zi = Zi,
    Pi = Pi,
    role = V(stool.ig)$role
  ), file.path(net_dir,"ZiPi_table.csv"), row.names=FALSE)
  
  #---------------------- SIMPLE PLOT ----------------------#
  p <- plot(stool.ig,
            vertex.size = 5,
            vertex.label = NA,
            edge.color = "grey80")
  
  png(file.path(net_dir, paste0("network_", sp_clean, ".png")),
      width = 1000, height = 800)
  plot(stool.ig, vertex.size=5, vertex.label=NA)
  dev.off()
  
  cat("Done:", sp, "\n")
}

cat("\n=== ALL NETWORKS DONE ===\n")