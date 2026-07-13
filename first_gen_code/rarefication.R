library(ggplot2)
library(edgeR)
library(DESeq2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)
library(ggClusterNet)


path<-"/home/bio/Genomics/dada2_github/soukaina_pasteur_salsabil/results_merge" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
ps <- base::readRDS("phyloseq_obj_full_silva_preferd.rds")

alppath <- file.path(path, "result_and_plot")
fs::dir_create(alppath)
rarepath = paste(alppath,paste0("/rarefication",methode,"/"),sep = "")
dir.create(rarepath)
sample_data(ps)$Group <- sample_data(ps)$Groups
ps <- prune_samples(sample_sums(ps) >= 0, ps)
#saveRDS(ps,"/home/bio/Genomics/dada2_github/kouatar_boufous_shareofsiol/results/phyloseq_rarefy.rds")
Group="Groups"
sample_data(ps)$Sample
# Subset your phyloseq object
rare <- mean(phyloseq::sample_sums(ps))/10


method = "Richness"
group = "Compartment"
start = 100
step = 3000

# library(microbiome)
phyRare = function(ps = ps,N = 3000){
  
  otb = as.data.frame(t(ggClusterNet::vegan_otu(ps)))
  otb1 = vegan::rrarefy(t(otb), N)
  ps = phyloseq::phyloseq(phyloseq::otu_table(as.matrix(otb1),taxa_are_rows = F),
                          phyloseq::sample_data(ps)
  )
  
  return(ps)
}


#---- 全部指标#----
all = c("observed" , "chao1"  , "diversity_inverse_simpson" , "diversity_gini_simpson",
        "diversity_shannon"   ,   "diversity_fisher"   ,  "diversity_coverage"     ,    "evenness_camargo",
        "evenness_pielou"    ,   "evenness_simpson"       ,    "evenness_evar" ,   "evenness_bulla",
        "dominance_dbp"      ,  "dominance_dmn"        ,      "dominance_absolute"   ,      "dominance_relative",
        "dominance_simpson"      ,    "dominance_core_abundance" ,  "dominance_gini"  ,           "rarity_log_modulo_skewness",
        "rarity_low_abundance"   ,    "rarity_noncore_abundance",  "rarity_rare_abundance")

#--- 运行计算#----
for (i in seq(start,max(phyloseq::sample_sums(ps)), by = step) ) {
  psRe = phyRare(ps = ps, N = i)
  
  
  
  if (method == "Richness") {
    count = as.data.frame(t(ggClusterNet::vegan_otu(psRe)))
    # head(count)
    x = t(count) ##转置，行为样本，列为OTU
    est = vegan::estimateR(x)
    index = est[1, ]
  }
  
  if (method %in% c("ACE")) {
    ap_phy = phyloseq::estimate_richness(psRe, measures =method)
    # head(ap_phy)
    index = ap_phy$ACE
  }
  
  if (method %in% all) {
    alp_mic = microbiome::alpha(psRe,index=method)
    # head(alp_mic)
    index = alp_mic[,1]
  }
  
  tab = data.frame(ID = names(phyloseq::sample_sums(psRe)))
  #得到多样性的列
  tab = cbind(tab,i,index)
  # head(tab)
  if (i == start) {
    result = tab
  }
  if (i != start) {
    result = rbind(result,tab)
  }
}


for (ii in 1:length(phyloseq::sample_sums(ps))) {
  result$i[result$i > phyloseq::sample_sums(ps)[ii][[1]]]
  df_filter= dplyr::filter(result, ID ==names(phyloseq::sample_sums(ps)[ii]) &i > phyloseq::sample_sums(ps)[ii][[1]])
  result$index
  result$index[result$i>phyloseq::sample_sums(ps)[ii][[1]]]
  a = result$i>phyloseq::sample_sums(ps)[ii][[1]]
  a[a == FALSE] = "a"
  b = result$ID == names(phyloseq::sample_sums(ps)[ii])
  b[b == FALSE] = "b"
  result$index[a== b] = NA
}
#----直接给列，添加分组#----
map = as.data.frame(phyloseq::sample_data(ps))
result$Group = map$Group

## 绘制稀释曲线
main_theme =theme(panel.grid.major=element_blank(),
                  panel.grid.minor=element_blank(),
                  plot.title = element_text(vjust = -8.5,hjust = 0.1),
                  axis.title.y =element_text(size = 7,face = "bold",colour = "black"),
                  axis.title.x =element_text(size = 7,face = "bold",colour = "black"),
                  axis.text = element_text(size = 7,face = "bold"),
                  axis.text.x = element_text(colour = "black",size = 7),
                  axis.text.y = element_text(colour = "black",size = 7),
                  legend.text = element_text(size = 7,face = "bold")
)
head(result)

result = result %>% dplyr::filter(index != "NA")
result$ID = as.factor(result$ID)

p = ggplot(data= result,aes(x = i,y = index,group = ID,color = Group)) +
  geom_line() +
  labs(x= "",y=method,title="") +theme_bw()+main_theme
p

#---分组求均值和标准误+se#---
data = result
groups= dplyr::group_by(data, Group,i)
data2 = dplyr::summarise(groups , mean(index), sd(index))
# head(data2)
colnames(data2) = c(colnames(data2)[1:2],"mean","sd")
# 按组均值绘图
p2 = ggplot(data= data2,aes(x = i,y = mean,colour = Group)) +
  geom_line()+
  labs(x= "",y=method,title="") +theme_bw()+main_theme
p2

# 组均值+标准差
p4 = ggplot(data=data2,aes(x = i,y = mean,colour = Group)) +
  geom_errorbar(data = data2,aes(ymin=mean - sd, ymax=mean + sd,colour = Group),alpha = 0.4, width=.1)+labs(x= "",y=method,title="") +theme_bw()+main_theme
p4



#--提供单个样本溪稀释曲线的绘制
p2_1 <- p +
  mytheme1 +
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1)
## 提供数据表格，方便输出
raretab <- result
head(raretab)

#--按照分组展示稀释曲线
p2_2 <- p2 +
  mytheme1 +
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1)
#--按照分组绘制标准差稀释曲线
p2_3 <- p4 +
  mytheme1 +
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1)

rarepath
FileName <- paste(rarepath,group,"_Alpha_rare_sample", ".pdf", sep = "")
ggsave(FileName, p2_1, width = 8, height =6)
FileName <- paste(rarepath,group,"_Alpha_rare_group", ".pdf", sep = "")
ggsave(FileName, p2_2, width = 8, height =6)
FileName <- paste(rarepath,group,"_Alpha_rare_groupwithSD", ".pdf", sep = "")
ggsave(FileName, p2_3, width = 8, height =6)
FileName <- paste(rarepath,group,"_Alpha_rare_sample", ".jpg", sep = "")
ggsave(FileName, p2_1, width = 8, height =6)
FileName <- paste(rarepath,group,"_Alpha_rare_group", ".jpg", sep = "")
ggsave(FileName, p2_2, width = 8, height =6)
FileName <- paste(rarepath,group,"_Alpha_rare_groupwithSD", ".jpg", sep = "")
ggsave(FileName, p2_3, width = 8, height =6)


FileName <- paste(rarepath,"/",group,"_Alpha_rare_data.csv", sep = "")
write.csv(raretab,FileName,sep = "")

