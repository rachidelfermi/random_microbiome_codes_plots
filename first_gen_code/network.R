library("gridExtra")
library("readr")
library ("phyloseq")
library("microbiome")
library("ggthemes")
library("ggplotify")
library("tidyverse")
library("vegan") 
library("DESeq2")
library("dendextend") 
library("viridis")
library("Biostrings")
library("ggplot2")
library("phangorn")
library("ape")
library("randomForest")
library("plyr")
library("dplyr")
library("reshape2")
library("ade4")
library("ggrepel")

# --- Load required libraries ---
library(phyloseq)
path <- "/home/bio/Genomics/dada2_github/prof_hirich_asari/anas_its_results/Anas_ITS/results"
setwd(path)
list.files()

################################################################################
# Load phyloseq + metadata
################################################################################

ps <- readRDS("phyloseq_obj_anas.rds")
ps <- prune_samples(sample_sums(ps) > 0, ps)

result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
netpath <- paste(result_path,"network/",sep = "")
fs::dir_create(netpath)
alppath =netpath

phyloseq::tax_table(ps)[, "Phylum"][is.na(phyloseq::tax_table(ps)[, "Phylum"]) |
                                      phyloseq::tax_table(ps)[, "Phylum"] == "" |
                                      phyloseq::tax_table(ps)[, "Phylum"] == "NA" |
                                      phyloseq::tax_table(ps)[, "Phylum"] == "NaN"] <- "Unassigned"
gnum = phyloseq::sample_data(ps)$Group %>% unique() %>% length()
methode <- "_"

#physeq_obj <- subset_samples(ps, Group == methode)
#physeq_obj <- ps_16s #ps_ITS
physeq_obj <- microbiome::transform(ps, "compositional")
# top n network
number_of_asv <- 100
# Count the total number of ASVs
num_ASVs <- ntaxa(physeq_obj)
cat("Total number of ASVs:", num_ASVs, "\n")

# Get the ASV abundance table
asv_table <- as.data.frame(otu_table(physeq_obj))

# Summarize the total abundance of each ASV
asv_abundance <- rowSums(asv_table) %>%
  sort(decreasing = TRUE)

# Extract the top 20 ASVs by abundance

top_20_asvs <- names(head(asv_abundance, number_of_asv))

# Subset the original phyloseq object to include only the top 20 ASVs
physeq_top_20 <- phyloseq::prune_taxa(top_20_asvs, physeq_obj)

# Verify the new phyloseq object contains only the top 20 ASVs
num_top_asvs <- phyloseq::ntaxa(physeq_top_20)
cat("Number of ASVs in the new phyloseq object:", num_top_asvs, "\n")
physeq_top_100 <- physeq_top_20
taxonomy_table <- phyloseq::tax_table(physeq_top_20)

# Convert the taxonomy table to a data frame for better visualization
taxonomy_ddf <- as.data.frame(taxonomy_table)


library(microbiome) # data analysis and visualisation
library(phyloseq) # also the basis of data object. Data analysis and visualisation
library(RColorBrewer) # nice color options
library(ggpubr) # publication quality figures, based on ggplot2
library(dplyr) # data handling
library(SpiecEasi) # Network analysis for sparse compositional data  
library(network)
library(intergraph)
#devtools::install_github("briatte/ggnet")
library(ggnet)
library(igraph)

ps1.stool.otu <- phyloseq::prune_taxa(taxa_sums(physeq_top_100) > 0, physeq_top_100)

# Add taxonomic classification to OTU ID
ps1.stool.otu.f <- microbiomeutilities::format_to_besthit(ps1.stool.otu)

head(phyloseq::tax_table(ps1.stool.otu))

head(phyloseq::tax_table(ps1.stool.otu.f))


otu.c <- t(otu_table(ps1.stool.otu.f)@.Data) #extract the otu table from phyloseq object

tax.c <- as.data.frame(phyloseq::tax_table(ps1.stool.otu.f)@.Data)#extract the taxonomy information

head(tax.c)

# In practice, use more repetitions
set.seed(1244)
net.c <- spiec.easi(otu.c, method='mb', icov.select.params=list(rep.num=300)) # reps have to increases for real data

saveRDS(net.c,paste0(group,"_",gsub(" ","",methode),number_of_asv,"_ASV","_net_300_infu.c.rds"))

#please use more numebr of rep.num (99 or 999) the paraemters 


## Create graph object and get edge values  

#net.c <- readRDS(paste0(group,"_",gsub(" ","",methode),number_of_asv,"_ASV","_net_300_infu.c.rds"))

class(net.c)

n.c <- symBeta(getOptBeta(net.c))

colnames(n.c) <- rownames(n.c) <- colnames(otu.c)

vsize <- log2(apply(otu.c, 2, mean)) # add log abundance as properties of vertex/nodes.


stool.ig <- graph.adjacency(n.c, mode='undirected', weighted = TRUE)
stool.ig # we can see all the attributes and weights
str(stool.ig)
# Check for any zero or negative weights
summary(E(stool.ig)$weight)
E(stool.ig)$weight <- abs(E(stool.ig)$weight)
# Save node attributes
node_df <- get.data.frame(stool.ig, what = "vertices")
write.csv(node_df, "rachid_ps_16s_nodes.csv", row.names = FALSE)

# Extract and save edge attributes (including weights)
edge_df <- get.data.frame(stool.ig, what = "edges")
write.csv(edge_df, "rachid_ps_16S_edges.csv", row.names = FALSE)
coords.fdr = layout_with_fr(stool.ig)

E(stool.ig)[weight > 0]$color<-"steelblue" #now color the edges based on their values positive is steelblue
E(stool.ig)[weight < 0]$color<-"orange"  #now color the edges based on their values

plot(stool.ig, layout=coords.fdr, vertex.size = 2, vertex.label.cex = 0.5)
# Strip off everything after the colon in vertex names
#V(stool.ig)$name <- sub(":.*", "", V(stool.ig)$name)


stool.net <- asNetwork(stool.ig)

network::set.edge.attribute(stool.net, "color", ifelse(stool.net %e% "weight" > 0, "steelblue", "orange"))

colnames(phyloseq::tax_table(physeq_obj))

phyla <- map_levels(colnames(otu.c), from = "best_hit", to = "Phylum", phyloseq::tax_table(ps1.stool.otu.f))
stool.net %v% "Phylum" <- phyla
stool.net %v% "nodesize" <- vsize
#phyloseq::tax_table(ps1.stool.otu.f)
network::set.edge.attribute(stool.net, "color", ifelse(stool.net %e% "weight" > 0, "steelblue", "orange"))


mycolors <- scale_color_manual(values = c("#a6cee3", "#1f78b4", "#b2df8a", "#33a02c","#fb9a99","#e31a1c","#fdbf6f","#ff7f00","#cab2d6","#6a3d9a","#ffff99","#b15928"))

p <- ggnet2(stool.net, node.color = "Phylum", 
            label = TRUE, node.size = 10, 
            label.size = 2, edge.color = "color") + guides(color=guide_legend(title="Phylum"), size = FALSE) + mycolors

p 
ggsave(paste0(netpath,"network_",'ps_16S_asv',"_", methode,".jpeg"), plot = p, width = 10, height = 8, dpi = 300, limitsize = FALSE)
saveRDS(
  object = p,
  file = paste0(netpath,"network_", 'ps_16S_asv', "_", methode, ".rds")
)
######################Lycium_intricatum###############



