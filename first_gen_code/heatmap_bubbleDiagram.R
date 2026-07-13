library(tibble)
path<-"/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_16s.rds")


sample_data(ps)$Group <- sample_data(ps)$Treatment

group="Treatment"
method="Wheat"
heattemp <-  file.path(path, "result_and_plot","heapmap_boplot")
heatpath <- file.path(heattemp,"heapmap_",method)
fs::dir_create(heatpath)

#ps <- subset_samples(ps, Plant == "Corn")
ps <- prune_samples(sample_sums(ps) > 10, ps)
map = phyloseq::sample_data(ps)
map$ID = row.names(map)
phyloseq::sample_data(ps) = map
j = 6

ps_tem = ps %>% 
  ggClusterNet::scale_micro(method = "TMM") %>%
  ggClusterNet::tax_glom_wt(ranks = j) 

#if the first one is not working use this 
# we change from TMM normatization to TSS
#j="Phylum"
#colnames(phyloseq::tax_table(ps))
#ps_tem <- ps %>% 
#   phyloseq::transform_sample_counts(function(x) x / sum(x)) %>%  # TSS normalization
#   phyloseq::tax_glom(taxrank = j ) # Aggregate taxa at the 'Phylum' level
# sample_data(ps_tem)

rowSD = function(x){
  apply(x,1, sd)
}

rowCV = function(x){
  rowSD(x)/rowMeans(x)
}

# if you are working with tss normalization
# id <- ps %>% 
#   phyloseq::transform_sample_counts(function(x) x / sum(x)) %>%  # TSS normalization
#   phyloseq::tax_glom(taxrank = j)  %>%
#   ggClusterNet::filter_OTU_ps(100) %>%
#   ggClusterNet::vegan_otu() %>%
#   t() %>% as.data.frame() %>%rowCV %>%
#   sort(decreasing = TRUE) %>%
#   head(20) %>%
#   names()

id <- ps %>% 
  ggClusterNet::scale_micro(method = "TMM") %>%
  ggClusterNet::tax_glom_wt(ranks = j) %>%
  ggClusterNet::filter_OTU_ps(100) %>%
  ggClusterNet::vegan_otu() %>%
  t() %>% as.data.frame() %>%rowCV %>%
  sort(decreasing = TRUE) %>%
  head(30) %>%
  names()


ps_rela= ps_tem
heatnum = 30
label=TRUE
col_cluster=TRUE
row_cluster=TRUE


map = phyloseq::sample_data(ps_rela)
map$ID = row.names(map)
phyloseq::sample_data(ps_rela) = map
otu = as.data.frame(t(ggClusterNet::vegan_otu(ps_rela)))
otu = as.matrix(otu[id,])
ps_heatm = phyloseq::phyloseq(
  phyloseq::otu_table(otu,taxa_are_rows = TRUE),
  phyloseq::tax_table(ps_rela),
  phyloseq::sample_data(ps_rela)
  
)

# print(ps_heatm)
datah <- as.data.frame(t(ggClusterNet::vegan_otu(ps_heatm)))
head(datah) 

######################################################################
###############
tax = as.data.frame(ggClusterNet::vegan_tax(ps_heatm))

otutaxh = cbind(datah,tax)
head(otutaxh)
###################################################################
otutaxh$id = paste(row.names(otutaxh),otutaxh$Phylum,sep = "_")
# otutaxh$id  = row.names(otutaxh)
row.names(otutaxh) = otutaxh$id 


data <- otutaxh[,c("id",phyloseq::sample_names(ps))]

rig <- data[,phyloseq::sample_names(ps)] %>% rowMeans() %>% as.data.frame()
head(rig)
###############################################################################"
#############""
colnames(rig) = "MeanAbundance"
rig$id = row.names(rig)
rig = rig %>% dplyr::arrange(MeanAbundance)
rig$id = factor(rig$id,levels = rig$id)
p_rig = ggplot(rig) + geom_bar(aes(y = id,x = MeanAbundance),
                               fill = "#A54657",
                               stat = "identity") + theme_void()

tem = data[,phyloseq::sample_names(ps)] %>% as.matrix()

tem = scale(t(tem)) %>% t() %>% 
  as.data.frame()
data[,phyloseq::sample_names(ps)] = tem



# data[data > 0.3]<-0.3
mat <- data[,-1] #drop gene column as now in rows

if (col_cluster ==  TRUE) {
  clust <- hclust(dist(mat %>% as.matrix())) # hclust with distance matrix
  ggtree_plot <- ggtree::ggtree(clust)
}
if (row_cluster ==  TRUE) {
  v_clust <- hclust(dist(mat %>% as.matrix() %>% t()))
  ggtree_plot_col <- ggtree::ggtree(v_clust) + ggtree::layout_dendrogram()
}

if (label ==  TRUE) {
  map = as.data.frame(phyloseq::sample_data(ps))
  map$ID = row.names(map)
  labels= ggplot(map, aes(x = ID, y=1, fill=Group)) + geom_tile() +
    scale_fill_brewer(palette = 'Set1',name=group) +
    theme_void()
}

map = phyloseq::sample_data(ps) %>% as_tibble() %>%
  dplyr::arrange(Group) %>% as.data.frame()
map$ID

pcm = reshape2::melt(data, id = c("id"))
pcm$variable = factor(pcm$variable,levels = map$ID)
pcm$id = factor(pcm$id,levels = rig$id)


p1 = ggplot(pcm, aes(y = id, x = variable)) + 
  # geom_point(aes(size = value,fill = value), alpha = 0.75, shape = 21) + 
  geom_tile(aes(size = value,fill = value))+
  scale_size_continuous(limits = c(0.000001, 100), range = c(2,25), breaks = c(0.1,0.5,1)) + 
  labs( y= "", x = "", size = "Relative Abundance (%)", fill = "")  + 
  # scale_fill_manual(values = colours, guide = FALSE) + 
  scale_x_discrete(limits = rev(levels(pcm$variable)))  + 
  scale_y_discrete(position = "right") +
  scale_fill_gradientn(colours =colorRampPalette(RColorBrewer::brewer.pal(11,"Spectral")[11:1])(60))+
  theme(
    panel.background=element_blank(),
    panel.grid=element_blank(),
    axis.text.x = element_text(colour = "black",angle = 90)
    
  )

colours = c( "#A54657",  "#582630", "#F7EE7F", "#4DAA57","#F1A66A","#F26157", "#F9ECCC", "#679289", "#33658A",
             "#F6AE2D","#86BBD8")
#----样本在y轴上
p2 = ggplot(pcm, aes(y = id, x = variable)) + 
  geom_point(aes(size = value,fill = value), alpha = 0.75, shape = 21) + 
  scale_size_continuous(limits = c(0.000001, 100), range = c(2,25), breaks = c(0.1,0.5,1)) + 
  labs( y= "", x = "", size = "Relative Abundance (%)", fill = "")  + 
  # scale_fill_manual(values = colours, guide = FALSE) + 
  scale_x_discrete(limits = rev(levels(pcm$variable)))  + 
  scale_y_discrete(position = "right")  +
  scale_fill_gradientn(colours =colorRampPalette(RColorBrewer::brewer.pal(11,"Spectral")[11:1])(60)) +
  theme(
    panel.background=element_blank(),
    panel.grid=element_blank(),
    axis.text.x = element_text(colour = "black",angle = 90)
    
  )

p1 <- p1  %>%
  aplot::insert_right(p_rig, width=.2) 
p2 <- p2  %>%
  aplot::insert_right(p_rig, width=.2) 
if (col_cluster ==  TRUE) {
  p1 <- p1  %>%
    aplot::insert_left(ggtree_plot, width=.2)
  p2 <- p2  %>%
    aplot::insert_left(ggtree_plot, width=.2)
}

if (row_cluster ==  TRUE) {
  p1 <- p1  %>%
    aplot::insert_top(labels, height=.02) 
  p2 <- p2  %>%
    aplot::insert_top(labels, height=.02) 
}

if (label ==  TRUE) {
  p1 <- p1  %>%
    aplot::insert_top(ggtree_plot_col, height=.1)
  p2 <- p2  %>%
    aplot::insert_top(ggtree_plot_col, height=.1)
}


# filename = paste(heatpath,"/",j,"_",method,"_", group, "_Topggheatmap.pdf",sep = "")
# ggsave(filename,p1,width = 14,height = (6 + heatnum/10))
# 
# filename = paste(heatpath,j,"_",method,"_", group, "_Topggbubble.pdf",sep = "")
# ggsave(filename,p2,width = 14,height = (6 + heatnum/10))

filename_rds2 <- paste0(heatpath, "/",j,"_",method,"_", group, "_Topggbubble.rds")
saveRDS(p2, file = filename_rds2)

filename = paste(heatpath,"/",j,"_",method,"_", group, "_Topggheatmap.png",sep = "")
ggsave(filename,p1,width = 14,height = (6 + heatnum/10))

filename_rds1 <- paste0(heatpath, "/", j,"_",method,"_", group, "_Topggheatmap.rds")
saveRDS(p1, file = filename_rds1)

filename = paste(heatpath,"/",j,"_",method,"_", group, "_Topggbubble.png",sep = "")
ggsave(filename,p2,width = 14,height = (6 + heatnum/10))

