#!/usr/bin/env Rscript

# ========== Libraries ==========
suppressPackageStartupMessages({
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
  library(scales)
})

# ========== Paths ==========
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S"  # <- edit if needed
setwd(path)

ps <- readRDS("phyloseq_obj_16s.rds")
ps <- prune_samples(sample_sums(ps) > 200, ps)

# Normalize labels
sd <- sample_data(ps) %>% as.data.frame()
sd$Plant <- case_when(
  str_detect(tolower(sd$Plant), "corn")  ~ "Corn",
  str_detect(tolower(sd$Plant), "wheat") ~ "Wheat",
  TRUE ~ as.character(sd$Plant)
)
sd$Type <- case_when(
  str_detect(tolower(sd$Type), "^root")       ~ "Root",
  str_detect(tolower(sd$Type), "^rhizo")      ~ "Rhizosphere",
  str_detect(tolower(sd$Type), "rhizosphere") ~ "Rhizosphere",
  TRUE ~ as.character(sd$Type)
)
sd$Groups <- paste(sd$Plant, sd$Type, sep = "_")
sample_data(ps) <- sample_data(sd)

# Ensure Genus exists & is filled
tt <- tax_table(ps)
if (!"Genus" %in% colnames(tt)) tt <- cbind(tt, Genus = NA_character_)
tt[, "Genus"][is.na(tt[, "Genus"]) | tt[, "Genus"] == "" | tt[, "Genus"] == "NaN"] <- "Unassigned"
tax_table(ps) <- tt

# Output dirs
result_path <- file.path(path, "result_and_plot")
netpath     <- file.path(result_path, "network")
dir_create(netpath)

# ========== Helpers ==========
build_ps_top <- function(ps_sub, number_of_asv = 100) {
  ps_sub <- microbiome::transform(ps_sub, "compositional")
  asv_table <- as.data.frame(otu_table(ps_sub))
  asv_abun  <- sort(rowSums(asv_table), decreasing = TRUE)
  top_ids   <- names(head(asv_abun, number_of_asv))
  ps_top    <- prune_taxa(top_ids, ps_sub)
  ps_top    <- prune_taxa(taxa_sums(ps_top) > 0, ps_top)
  microbiomeutilities::format_to_besthit(ps_top)
}

find_saved_net <- function(group_dir) {
  cand <- dir_ls(group_dir, regexp = "_ASV_net_mb\\.rds$", fail = FALSE)
  if (length(cand) == 0) cand <- dir_ls(group_dir, regexp = "_ASV_net_.*\\.rds$", fail = FALSE)
  if (length(cand) == 0) return(NA_character_)
  cand[1]
}

# ========== Load + Plot per group ==========
group_dirs <- dir_ls(netpath, type = "directory", regexp = "Group_")
if (length(group_dirs) == 0) stop("No Group_* directories under: ", netpath)

number_of_asv <- 100  # must match fitting time

for (gdir in group_dirs) {
  grp <- sub("^Group_", "", path_file(gdir))
  message("\n=== Plotting saved network for: ", grp, " ===")
  
  netfile <- find_saved_net(gdir)
  if (is.na(netfile)) { message("  -> No net.c file in ", gdir, " (skip)"); next }
  
  net.c <- readRDS(netfile)
  
  # Rebuild names/sizes (no refit)
  ps_sub <- subset_samples(ps, Groups == grp)
  if (nsamples(ps_sub) == 0) { message("  -> No samples for ", grp, " (skip)"); next }
  ps_top_f <- build_ps_top(ps_sub, number_of_asv)
  
  otu.c    <- t(otu_table(ps_top_f)@.Data)   # samples x taxa (best_hit names)
  taxa_ids <- colnames(otu.c)
  
  # node sizes: mean abundance -> rescale to positive 4..11
  vsize_raw <- log2(pmax(1e-12, apply(otu.c, 2, mean)))
  vsize     <- scales::rescale(vsize_raw, to = c(4, 11))
  
  # adjacency from saved model
  n.c <- symBeta(getOptBeta(net.c))
  if (ncol(n.c) != length(taxa_ids)) {
    stop("Dimension mismatch: saved net nodes = ", ncol(n.c),
         " vs. current top-ASV = ", length(taxa_ids),
         ". Keep number_of_asv consistent.")
  }
  colnames(n.c) <- rownames(n.c) <- taxa_ids
  
  # igraph
  g <- graph_from_adjacency_matrix(n.c, mode = "undirected", weighted = TRUE, diag = FALSE)
  V(g)$name <- taxa_ids
  
  # edge sign/color
  sign_mat  <- sign(n.c)
  edge_ends <- ends(g, E(g))
  e_sign    <- apply(edge_ends, 1, function(x) sign_mat[x[1], x[2]])
  E(g)$weight <- abs(E(g)$weight)
  E(g)$color  <- ifelse(e_sign >= 0, "steelblue", "orange")
  
  # to network
  net <- intergraph::asNetwork(g)
  network.vertex.names(net) <- V(g)$name
  
  # Genus mapping (robust)
  tax_tab   <- as.data.frame(tax_table(ps_top_f))
  genus_col <- names(tax_tab)[tolower(names(tax_tab)) == "genus"]
  if (length(genus_col) == 0) genus_col <- tail(names(tax_tab), 1)
  
  v_ids <- network.vertex.names(net)
  t_ids <- rownames(tax_tab)
  m <- match(v_ids, t_ids)
  if (anyNA(m)) message("  WARNING: ", sum(is.na(m)), " vertices had no Genus match; set to 'Unassigned'.")
  
  genera <- tax_tab[[genus_col]][m]
  genera[is.na(genera) | genera == "" | genera == "NaN"] <- "Unassigned"
  
  net %v% "Genus"    <- genera
  net %v% "nodesize" <- vsize
  
  # color palette & legend (Genus only)
  genus_levels <- names(sort(table(genera), decreasing = TRUE))
  pal_vals <- setNames(scales::hue_pal(l = 65, c = 100)(length(genus_levels)), genus_levels)
  
  p <- ggnet2(
    net,
    node.color = "Genus",
    node.size  = "nodesize",
    label      = TRUE,
    label.size = 3,
    edge.color = "color",
    edge.alpha = 0.6,
    edge.size  = 0.5
  ) +
    scale_color_manual(values = pal_vals, breaks = genus_levels, drop = FALSE) +
    guides(
      color = guide_legend(
        title = "Genus",
        ncol = 3,
        override.aes = list(size = 4)
      ),
      size = "none"              # hide node-size legend (prevents the black dot column)
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      legend.position = "right",
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 10, face = "bold"),
      axis.title = element_blank(),
      axis.text  = element_blank(),
      axis.ticks = element_blank()
    )
  
  # save
  print(p)
  safe_grp <- gsub("[^A-Za-z0-9_]+", "", grp)
  ggsave(file.path(netpath, paste0("network_Genus_ps_16S_asv_", safe_grp, ".jpeg")),
         p, width = 12, height = 8, dpi = 300, limitsize = FALSE)
  saveRDS(p, file.path(netpath, paste0("network_Genus_ps_16S_asv_", safe_grp, ".rds")))
  message("  -> Saved: ", file.path(netpath, paste0("network_Genus_ps_16S_asv_", safe_grp, ".jpeg")))
}

message("\nAll done.")
