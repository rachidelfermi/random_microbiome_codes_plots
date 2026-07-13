# =========================
# Libraries (used only)
# =========================
library(phyloseq)
library(microbiome)
library(dplyr)
library(stringr)
library(fs)
library(SpiecEasi)
library(network)
library(intergraph)
library(ggnet)
library(igraph)
library(ggplot2)
library(microbiomeutilities)

# =========================
# Paths + data (once)
# =========================
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
setwd(path)

ps <- readRDS("phyloseq_obj_its.rds")
ps <- prune_samples(sample_sums(ps) > 200, ps)

# =========================
# Normalize labels + Groups
# =========================
sd <- sample_data(ps) %>% as.data.frame()
sd$Plant <- dplyr::case_when(
  stringr::str_detect(tolower(sd$Plant), "corn")  ~ "Corn",
  stringr::str_detect(tolower(sd$Plant), "wheat") ~ "Wheat",
  TRUE ~ as.character(sd$Plant)
)
sd$Type <- dplyr::case_when(
  stringr::str_detect(tolower(sd$Type), "^root")       ~ "Root",
  stringr::str_detect(tolower(sd$Type), "^rhizo")      ~ "Rhizosphere",
  stringr::str_detect(tolower(sd$Type), "rhizosphere") ~ "Rhizosphere",
  TRUE ~ as.character(sd$Type)
)
sd$Groups <- paste(sd$Plant, sd$Type, sep = "_")  # e.g., Corn_Root
sample_data(ps) <- sd

# =========================
# Output dirs (once)
# =========================
result_path <- paste0(path, "/result_and_plot/")
fs::dir_create(result_path)
netpath <- paste0(result_path, "network/")
fs::dir_create(netpath)
alppath <- netpath

# =========================
# Your original structure
# =========================
physeq_obj <- ps
group <- "Plant"

# Keep your 'Group' usage exactly as in your script
sample_data(physeq_obj)$Group <- sample_data(physeq_obj)$Groups
phyloseq::tax_table(physeq_obj)[, "Phylum"][
  is.na(phyloseq::tax_table(physeq_obj)[, "Phylum"]) |
    phyloseq::tax_table(physeq_obj)[, "Phylum"] == ""  |
    phyloseq::tax_table(physeq_obj)[, "Phylum"] == "NaN"
] <- "Unassigned"

gnum <- phyloseq::sample_data(physeq_obj)$Group %>% unique() %>% length()

# =========================
# Loop over each Plant_Type group
# =========================
all_groups <- phyloseq::sample_data(physeq_obj)$Group %>% as.character() %>% unique()

for (methode in all_groups) {
  
  # --- keep your lines intact ---
  ps <- physeq_obj
  physeq_obj_sub <- subset_samples(ps, Group == methode)
  physeq_obj_sub <- microbiome::transform(physeq_obj_sub, "compositional")
  
  # Per-group dir to avoid overwriting node/edge CSVs
  outdir <- file.path(netpath, paste0("Group_", gsub("[^A-Za-z0-9_]+","", methode)))
  fs::dir_create(outdir)
  old_wd <- getwd()
  setwd(outdir)
  
  # ----------------- original network block (unchanged) -----------------
  number_of_asv <- 100
  num_ASVs <- ntaxa(physeq_obj_sub)
  cat("Total number of ASVs:", num_ASVs, "\n")
  
  asv_table <- as.data.frame(otu_table(physeq_obj_sub))
  asv_abundance <- rowSums(asv_table) %>% sort(decreasing = TRUE)
  top_20_asvs <- names(head(asv_abundance, number_of_asv))
  physeq_top_20 <- phyloseq::prune_taxa(top_20_asvs, physeq_obj_sub)
  num_top_asvs <- phyloseq::ntaxa(physeq_top_20)
  cat("Number of ASVs in the new phyloseq object:", num_top_asvs, "\n")
  physeq_top_100 <- physeq_top_20
  taxonomy_table <- phyloseq::tax_table(physeq_top_20)
  taxonomy_ddf <- as.data.frame(taxonomy_table)
  
  ps1.stool.otu <- phyloseq::prune_taxa(taxa_sums(physeq_top_100) > 0, physeq_top_100)
  
  # Add taxonomic classification to OTU ID
  ps1.stool.otu.f <- microbiomeutilities::format_to_besthit(ps1.stool.otu)
  
  head(phyloseq::tax_table(ps1.stool.otu))
  head(phyloseq::tax_table(ps1.stool.otu.f))
  
  otu.c <- t(otu_table(ps1.stool.otu.f)@.Data)
  tax.c <- as.data.frame(phyloseq::tax_table(ps1.stool.otu.f)@.Data)
  head(tax.c)
  
  set.seed(1244)
  net.c <- spiec.easi(otu.c, method='mb', icov.select.params=list(rep.num=500))
  saveRDS(net.c, paste0(group,"_", gsub(" ","",methode), number_of_asv, "_ASV", "_net_300_infu.c.rds"))
  
  class(net.c)
  n.c <- symBeta(getOptBeta(net.c))
  colnames(n.c) <- rownames(n.c) <- colnames(otu.c)
  vsize <- log2(apply(otu.c, 2, mean))
  
  stool.ig <- graph.adjacency(n.c, mode='undirected', add.rownames = TRUE, weighted = TRUE)
  stool.ig
  str(stool.ig)
  summary(E(stool.ig)$weight)
  E(stool.ig)$weight <- abs(E(stool.ig)$weight)
  
  node_df <- get.data.frame(stool.ig, what = "vertices")
  write.csv(node_df, "rachid_ps_16s_nodes.csv", row.names = FALSE)
  edge_df <- get.data.frame(stool.ig, what = "edges")
  write.csv(edge_df, "rachid_ps_16S_edges.csv", row.names = FALSE)
  
  coords.fdr <- layout_with_fr(stool.ig)
  
  E(stool.ig)[weight > 0]$color <- "steelblue"
  E(stool.ig)[weight < 0]$color <- "orange"
  
  plot(stool.ig, layout=coords.fdr, vertex.size = 2, vertex.label.cex = 0.5)
  
  stool.net <- asNetwork(stool.ig)
  network::set.edge.attribute(stool.net, "color", ifelse(stool.net %e% "weight" > 0, "steelblue", "orange"))
  
  colnames(phyloseq::tax_table(physeq_obj_sub))
  phyla <- map_levels(
    colnames(otu.c), from = "best_hit", to = "Phylum",
    phyloseq::tax_table(ps1.stool.otu.f)
  )
  stool.net %v% "Phylum" <- phyla
  stool.net %v% "nodesize" <- vsize
  network::set.edge.attribute(stool.net, "color", ifelse(stool.net %e% "weight" > 0, "steelblue", "orange"))
  
  mycolors <- scale_color_manual(values = c("#a6cee3", "#1f78b4", "#b2df8a", "#33a02c",
                                            "#fb9a99","#e31a1c","#fdbf6f","#ff7f00",
                                            "#cab2d6","#6a3d9a","#ffff99","#b15928"))
  
  p <- ggnet2(stool.net, node.color = "Phylum",
              label = TRUE, node.size = 10,
              label.size = 2, edge.color = "color") +
    guides(color = guide_legend(title="Phylum"), size = FALSE) + mycolors
  
  p
  ggsave(paste0(netpath, "network_", 'ps_16S_asv', "_", methode, ".jpeg"),
         plot = p, width = 10, height = 8, dpi = 300, limitsize = FALSE)
  saveRDS(object = p,
          file = paste0(netpath, "network_", 'ps_16S_asv', "_", methode, ".rds"))
  # ----------------- end unchanged block -----------------
  
  setwd(old_wd)
}
