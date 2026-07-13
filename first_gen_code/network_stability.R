

# path<-"/home/bio/Genomics/dada2_github/prof_hirich_asari/hafta16sRESULTS/hafsa_roots" # CHANGE ME to the directory containing the fastq files after unzipping.
# 
# 
# setwd(path)
# list.files(path)
# getwd()
# load("results/physeq_obj.RData")
path="/home/bio/Genomics/dada2_github/kouatar_boufous_shareofsiol/results"
setwd(path)
alppath = paste(path,"/alpha/",sep = "")
dir.create(alppath)
#load("/home/bio/Genomics/dada2_github/vaginal/Results_alldata/results/physeq_obj.RData")
physeq_obj = base::readRDS("physeq_obj.rds")
physeq_obj <- prune_samples(sample_sums(physeq_obj) > 1000, physeq_obj)
#---------多种指标alpha多样性分析加出图-标记显著性
#sample_data(physeq_obj)
#physeq_obj <- subset_taxa(physeq_obj, Phylum != "Fungi Kingdom")
#physeq_obj <- microbiome::transform(physeq_obj, "compositional")
group <- "Orchard"
sample_data(physeq_obj)$Group<-sample_data(physeq_obj)$Orchard
phyloseq::sample_data(physeq_obj)$Group %>%unique()
gnum = phyloseq::sample_data(ps)$Group %>% unique() %>% length()

#" "Rhizosphere" "Control"     "Roots"       "Bulk Soil"  
#"Old fertilized"       "Young non fertilized" "Young fertilized"     "Old non fertilized" 
methode <- "Bulk Soil"

physeq_obj <- subset_samples(physeq_obj, Compartment == methode)

physeq_obj <- microbiome::transform(physeq_obj, "compositional")
ps <- physeq_obj
netpath = paste(path,"/network2/",sep = "")
dir.create(netpath)

library(igraph)
library(sna)
library(phyloseq)
library(ggClusterNet)

result = ggClusterNet::network.2(ps = ps, 
                                 N = 500,
                                 big = TRUE,
                                 maxnode = 5,
                                 select_layout = TRUE,
                                 layout_net = "model_maptree2",
                                 r.threshold=0.6,
                                 p.threshold=0.05,
                                 label = FALSE,
                                 path = netpath,
                                 zipi = F,
                                 ncol = gnum,
                                 nrow = 1,
                                 # method = "sparcc",
                                 fill = "Phylum"
)


# 全部样本的网络比对
p4_1 = result[[1]] + mytheme1
# 全部样本网络参数比对
data = result[[2]]
plotname1 = paste(netpath,"/network_all.pdf",sep = "")
ggsave(plotname1, p4_1,width = 6*gnum,height = 6,limitsize = FALSE)
# plotname1 = paste(netpath,"/network_all.jpg",sep = "")
# ggsave(plotname1, p4_1,width = 16*gnum,height = 16)
tablename <- paste(netpath,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
# 全部样本的网络比对
p4_2 = result[[3]] + 
  scale_fill_brewer(palette = "Paired") +
  mytheme1
plotname1 = paste(netpath,"/network_all_cover.pdf",sep = "")
ggsave(plotname1, p4_2,width = 10*gnum,height = 10,limitsize = FALSE)


##########################################################################################
netpath = paste(path,"/network_igraph/",sep = "")
dir.create(netpath)
# map = sample_data(ps)
# map$Group = "one"
# sample_data(ps16s) = map
library(igraph)
library(ggnewscale)

result = network.i(ps =  ps,
                   N = 500,
                   r.threshold=0.8,
                   big = TRUE,
                   select_layout = TRUE,
                   method = "pearson",
                   scale = FALSE,
                   layout_net = "model_igraph2",
                   p.threshold=0.05,
                   label = FALSE,
                   path = netpath ,
                   ncol = gnum,
                   nrow = 1,
                   zipi = FALSE,
                   order = NULL
)


p1 = result[[1]]

dat = result[[2]]
tablename <- paste(netpath,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(dat,tablename)
p = result[[5]]
library(ggpubr)
plotname1 = paste(netpath,"/network_all.pdf",sep = "")
ggsave(plotname1, p1,width = 3*gnum,height = 2.5,limitsize = FALSE)
ggexport(filename=plotname1,plot= p1,width = 3*gnum,height = 2.5,limitsize = FALSE)
plotname1 = paste(netpath,"/network_all2.pdf",sep = "")
ggsave(plotname1, p,width = 6*gnum,height = 6,limitsize = FALSE)


library(ggClusterNet)

library(tidyverse)
library(igraph)
library(tidyfst)

netpath = paste(path,"/network_stab/",sep = "")
dir.create(netpath)

res = module.compare.m(
  ps = ps,
  Top = 200,
  degree = TRUE,
  zipi = FALSE,
  r.threshold= 0.8,
  p.threshold=0.05,
  method = "spearman",
  padj = F,
  n = 3)
#> [1] 2 8


p = res[[1]]
p
