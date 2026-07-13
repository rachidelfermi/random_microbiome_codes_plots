library(phyloseq)
library(SpiecEasi)
library(ape)     
setwd("/home/bio/Genomics/dada2_github/salma_data_harmala")
## =========================
## 2) Load phyloseq & attach IQ-TREE tree
## =========================
ps <- readRDS("phyloseq_obj_Salma-soil.rds")

# Attach the ML tree produced by IQ-TREE v3
tree_ml <- read.tree("iqtree_quick.treefile")
phy_tree(ps) <- tree_ml

asv_root.net <- spiec.easi(otu_table(ps), method='mb', lambda.min.ratio=1e-2,
                          nlambda=20, pulsar.params=list(rep.num=50))

## Create igraph objects
ig.mb     <- adj2igraph(getRefit(asv_root.net))
library(igraph)
## set size of vertex proportional to clr-mean
vsize    <- rowMeans(clr(asv_tab, 1))+6
am.coord <- layout.fruchterman.reingold(ig.mb)

par(mfrow=c(1,3))
plot(ig.mb, layout=am.coord, vertex.size=vsize, vertex.label=NA, main="MB")
