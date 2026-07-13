library(ggplot2)
library(edgeR)
library(DESeq2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)


path<-"/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
physeq_obj <- base::readRDS("phyloseq_obj_its.rds")
physeq_obj <- prune_samples(sample_sums(physeq_obj) > 100, physeq_obj)

sample_data(physeq_obj)$Group <- sample_data(physeq_obj)$Type
methode <- "Corn"
ps <- physeq_obj
#physeq_sub <- subset_samples(physeq_obj, Plant == methode)
ps <- physeq_sub
# Subset to keep only samples in "Control" or "CC after treatment"

alppath <- file.path(path, "result_and_plot")
fs::dir_create(alppath)
diffpath = paste(alppath,paste0("/diff_tax_",methode,"/"),sep = "")
dir.create(diffpath)

diffpath.1 = paste(alppath,paste0("/DEsep2_",methode,"/"),sep = "")
dir.create(diffpath.1)

diffpath.2 = diffpath.1
# 准备脚本
group  = "Group"
pvalue = 0.05
lfc = 0
artGroup = NULL
method = "TMM"
j = 6
path = diffpath
b = NULL

# Process phyloseq object based on taxonomic ranks
if (j %in% c("OTU","gene","meta")) {
  ps = ps 
} else if (j %in% c(1:7)) {
  ps = ps %>% 
    ggClusterNet::tax_glom_wt(ranks = j)
} else if (j %in% c("Kingdom","Phylum","Class","Order","Family","Genus","Species")) {
  
} else {
  ps = ps
  print("Unknown j, please check")
}

sub_design <- as.data.frame(phyloseq::sample_data(ps))

Desep_group <- as.character(levels(as.factor(sub_design$Group)))
Desep_group
#> [1] "Group1" "Group2" "Group3"

if ( is.null(artGroup)) {
  #--构造两两组合#-----
  aaa = combn(Desep_group,2)
  # sub_design <- as.data.frame(sample_data(ps))
}
if (!is.null(artGroup)) {
  aaa  = as.matrix(b)
}
otu_table = as.data.frame(ggClusterNet::vegan_otu(ps))
count = as.matrix(otu_table)
count <- t(count)
sub_design <- as.data.frame(phyloseq::sample_data(ps))
#sub_design$Group <- factor(make.names(sub_design$Group))
dim(sub_design)

#> [1] 18  2
sub_design$SampleType = as.character(sub_design$Group)
sub_design$SampleType <- as.factor(sub_design$Group)
# create DGE list
d = edgeR::DGEList(counts=count, group=sub_design$SampleType)
d$samples

d = edgeR::calcNormFactors(d,method=method)#默认为TMM标准化

# Building experiment matrix
design.mat = model.matrix(~ 0 + d$samples$group)
colnames(design.mat)=levels(sub_design$SampleType)
d2 = edgeR::estimateGLMCommonDisp(d, design.mat)
d2 = edgeR::estimateGLMTagwiseDisp(d2, design.mat)
fit = edgeR::glmFit(d2, design.mat)

#------------根据分组提取需要的差异结果#------------
for (i in 1:dim(aaa)[2]) {
  # i = 1
  Desep_group = aaa[,i]
  print( Desep_group)
  
  # head(design)
  # 设置比较组写在前面的分组为enrich表明第一个分组含量高
  # ?limma::makeContrasts
  group = paste(Desep_group[1],Desep_group[2],sep = "-")
  group
  BvsA <- limma::makeContrasts(contrasts =  group,levels=c( as.character(levels(as.factor(sub_design$Group)))) )#注意是以GF1为对照做的比较
  # 组间比较,统计Fold change, Pvalue
  lrt = edgeR::glmLRT(fit,contrast=BvsA)
  
  # FDR检验，控制假阳性率小于5%
  de_lrt = edgeR::decideTestsDGE(lrt, adjust.method="fdr", p.value=pvalue,lfc=lfc)#lfc=0这个是默认值
  summary(de_lrt)
  # 导出计算结果
  x=lrt$table
  x$sig=de_lrt
  head(x)
  #------差异结果符合otu表格的顺序
  row.names(count)[1:6]
  
  x <- cbind(x, padj = p.adjust(x$PValue, method = "fdr"))
  enriched = row.names(subset(x,sig==1))
  depleted = row.names(subset(x,sig==-1))
  
  x$level = as.factor(ifelse(as.vector(x$sig) ==1, "enriched",ifelse(as.vector(x$sig)==-1, "depleted","nosig")))
  x = data.frame(row.names = row.names(x),logFC = x$logFC,level = x$level,p = x$PValue)
  head(x)
  # colnames(x) = paste(group,colnames(x),sep = "")
  # x = res
  # head(x)
  #------差异结果符合otu表格的顺序
  # x = data.frame(row.names = row.names(x),logFC = x$log2FoldChange,level = x$level,p = x$pvalue) 
  x1 = x %>%
    dplyr::filter(level %in% c("enriched","depleted","nosig") )
  head(x1)
  x1$Genus = row.names(x1)
  # x$level = factor(x$level,levels = c("enriched","depleted","nosig"))
  if (nrow(x1)<= 1) {
    
  }
  x2 <- x1 %>% 
    dplyr::mutate(ord = logFC^2) %>%
    dplyr::filter(level != "nosig") %>%
    dplyr::arrange(desc(ord)) %>%
    head(n = 5)
  
  file = paste(path,"/",group,j,"_","Edger_Volcano_Top5.csv",sep = "")
  write.csv(x2,file,quote = F)
  head(x2)
  
  p <- ggplot(x1,aes(x =logFC ,y = -log2(p), colour=level)) +
    geom_point() +
    geom_hline(yintercept=-log10(0.2),
               linetype=4,
               color = 'black',
               size = 0.5) +
    geom_vline(xintercept=c(-1,1),
               linetype=3,
               color = 'black',
               size = 0.5) +
    ggrepel::geom_text_repel(data=x2, aes(x =logFC ,y = -log2(p), label=Genus), size=1) +
    scale_color_manual(values = c('blue2','red2', 'gray30')) + 
    ggtitle(group) + theme_bw()
  
  p
  
  file = paste(path,"/",group,j,"_","Edger_Volcano.pdf",sep = "")
  ggsave(file,p,width = 5,height = 4)
  
  file = paste(path,"/",group,j,"_","Edger_Volcano.png",sep = "")
  ggsave(file,p,width = 6,height = 4,dpi=300)
  
  file = paste(path,"/",group,j,"_","Edger_Volcano.svg",sep = "")
  ggsave(file,p,width = 8,height = 6)
  
  
  colnames(x) = paste(group,colnames(x),sep = "")
  
  
  
  if (i ==1) {
    table =x
  }
  if (i != 1) {
    table = cbind(table,x)
  }
}
#> [1] "Group1" "Group2"
#> [1] "Group1" "Group3"
#> [1] "Group2" "Group3"

x = table

###########添加物种丰度#----------
# dim(count)
# str(count)
count = as.matrix(count)
norm = t(t(count)/colSums(count)) #* 100 # normalization to total 100
dim(norm)
#> [1] 39 18
norm1 = norm %>%
  t() %>% as.data.frame()
# head(norm1)
#数据分组计算平均值
library("tidyverse")
head(norm1)


iris.split <- split(norm1,as.factor(sub_design$SampleType))
iris.apply <- lapply(iris.split,function(x)colMeans(x))
# 组合结果
iris.combine <- do.call(rbind,iris.apply)
norm2= t(iris.combine)

#head(norm)
str(norm2)
#>  num [1:39, 1:3] 1.56e-01 3.58e-02 2.84e-06 8.69e-03 6.02e-02 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : chr [1:39] "Acidobacteria" "Actinobacteria" "Aminicenantes" "Armatimonadetes" ...
#>   ..$ : chr [1:3] "Group1" "Group2" "Group3"
norm2 = as.data.frame(norm2)
# dim(x)
head(norm2)

x = cbind(x,norm2)
head(x)
#在加入这个文件taxonomy时，去除后面两列不相干的列
# 读取taxonomy，并添加各列名称

if (!is.null(ps@tax_table)) {
  taxonomy = as.data.frame(ggClusterNet::vegan_tax(ps))
  head(taxonomy)
  # taxonomy <- as.data.frame(tax_table(ps1))
  
  #发现这个注释文件并不适用于直接作图。
  #采用excel将其分列处理，并且删去最后一列，才可以运行
  if (length(colnames(taxonomy)) == 6) {
    colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus")
  }else if (length(colnames(taxonomy)) == 7) {
    colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus","species")
  }else if (length(colnames(taxonomy)) == 8) {
    colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus","species","rep")
  }
  # colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus")
  
  # Taxonomy排序，并筛选OTU表中存在的
  library(dplyr)
  taxonomy$id=rownames(taxonomy)
  # head(taxonomy)
  tax = taxonomy[row.names(x),]
  x = x[rownames(tax), ] # reorder according to tax
  
  if (length(colnames(taxonomy)) == 7) {
    x = x[rownames(tax), ] # reorder according to tax
    x$phylum = gsub("","",tax$phylum,perl=TRUE)
    x$class = gsub("","",tax$class,perl=TRUE)
    x$order = gsub("","",tax$order,perl=TRUE)
    x$family = gsub("","",tax$family,perl=TRUE)
    x$genus = gsub("","",tax$genus,perl=TRUE)
    # x$species = gsub("","",tax$species,perl=TRUE)
  }else if (length(colnames(taxonomy)) == 8) {
    x$phylum = gsub("","",tax$phylum,perl=TRUE)
    x$class = gsub("","",tax$class,perl=TRUE)
    x$order = gsub("","",tax$order,perl=TRUE)
    x$family = gsub("","",tax$family,perl=TRUE)
    x$genus = gsub("","",tax$genus,perl=TRUE)
    x$species = gsub("","",tax$species,perl=TRUE)
  }else if (length(colnames(taxonomy)) == 9) {
    x = x[rownames(tax), ] # reorder according to tax
    x$phylum = gsub("","",tax$phylum,perl=TRUE)
    x$class = gsub("","",tax$class,perl=TRUE)
    x$order = gsub("","",tax$order,perl=TRUE)
    x$family = gsub("","",tax$family,perl=TRUE)
    x$genus = gsub("","",tax$genus,perl=TRUE)
    x$species = gsub("","",tax$species,perl=TRUE)
    
  }
  
} else {
  x = cbind(x,tax)
}


res = x
head(res) 

filename = paste(diffpath.2,"","_",j,"_","edger_all.csv",sep = "")
write.csv(res,filename)


group  = "Group"
pvalue = 0.05
artGroup = NULL
path = diffpath



# ps = ps %>% 
#   ggClusterNet::tax_glom_wt(ranks = j)
if (j %in% c("OTU","gene","meta")) {
  ps = ps 
} else if (j %in% c(1:7)) {
  ps = ps %>% 
    ggClusterNet::tax_glom_wt(ranks = j)
} else if (j %in% c("Kingdom","Phylum","Class","Order","Family","Genus","Species")){
  
} else {
  ps = ps
  print("unknown j, checked please")
}
#> NULL


Desep_group <- ps %>% 
  phyloseq::sample_data() %>%
  .$Group %>%
  as.factor() %>%
  levels() %>%
  as.character()

if ( is.null(artGroup)) {
  #--构造两两组合#-----
  aaa = combn(Desep_group,2)
  # sub_design <- as.data.frame(sample_data(ps))
} else if (!is.null(artGroup)) {
  aaa  = as.matrix(b )
}

count <-  ps %>% 
  ggClusterNet::vegan_otu() %>% round(0) %>%
  t() 


map = ps %>% 
  phyloseq::sample_data() %>%
  as.tibble() %>%
  as.data.frame()

library(DESeq2)
dds <- DESeq2::DESeqDataSetFromMatrix(countData = count,
                                      colData = map,
                                      design = ~ Group)

dds2 <- estimateSizeFactors(dds, type = "poscounts")
dds2 <- DESeq(dds2, fitType = "parametric")
# resultsNames(dds2)


#------------根据分组提取需要的差异结果#------------
for (i in 1:dim(aaa)[2]) {
  # i = 1
  Desep_group = aaa[,i]
  print( Desep_group)
  
  
  # head(design)
  # 设置比较组写在前面的分组为enrich表明第一个分组含量高
  
  group = paste(Desep_group[1],Desep_group[2],sep = "-")
  group
  
  # 将结果用results()函数来获取，赋值给res变量
  res <-  DESeq2::results(dds2, contrast=c("Group",Desep_group ),alpha=0.05)
  # 导出计算结果
  
  x = res
  head(x)
  #------差异结果符合otu表格的顺序
  
  x$level = as.factor(ifelse(as.vector(x$padj) < 0.05 & x$log2FoldChange > 0, "enriched",
                             ifelse(as.vector(x$padj) < 0.05 &x$log2FoldChange < 0, "depleted","nosig")))
  
  
  x = data.frame(row.names = row.names(x),logFC = x$log2FoldChange,level = x$level,p = x$pvalue) 
  x1 = x %>%
    filter(level %in% c("enriched","depleted","nosig") )
  head(x1)
  x1$Genus = row.names(x1)
  # x$level = factor(x$level,levels = c("enriched","depleted","nosig"))
  
  x2 <- x1 %>% 
    dplyr::mutate(ord = logFC^2) %>%
    dplyr::filter(level != "nosig") %>%
    dplyr::arrange(desc(ord)) %>%
    head(n = 5)
  
  file = paste(path,"/",group,j,"_","DESep2_Volcano_Top5.csv",sep = "")
  write.csv(x2,file,quote = F)
  head(x2)
  
  p <- ggplot(x1,aes(x =logFC ,y = -log2(p), colour=level)) +
    geom_point() +
    geom_hline(yintercept=-log10(0.2),
               linetype=4,
               color = 'black',
               size = 0.5) +
    geom_vline(xintercept=c(-1,1),
               linetype=3,
               color = 'black',
               size = 0.5) +
    ggrepel::geom_text_repel(data=x2, aes(x =logFC ,y = -log2(p), label=Genus), size=1) +
    scale_color_manual(values = c('blue2','red2', 'gray30')) + 
    ggtitle(group) + theme_bw()
  
  p
  
  file = paste(path,"/",group,j,"_","DESep2_Volcano.pdf",sep = "")
  ggsave(file,p,width = 6,height = 4)
  
  file = paste(path,"/",group,j,"_","DESep2_Volcano.png",sep = "")
  ggsave(file,p,width = 6,height = 4)
  
  file = paste(path,"/",group,j,"_","DESep2_Volcano.svg",sep = "")
  ggsave(file,p,width =8,height = 6)

  colnames(x) = paste(group,colnames(x),sep = "")
  
  
  if (i ==1) {
    table =x
  }
  if (i != 1) {
    table = cbind(table,x)
  }
}
#> [1] "Group1" "Group2"
#> [1] "Group1" "Group3"
#> [1] "Group2" "Group3"


count = as.matrix(count)
norm = t(t(count)/colSums(count)) #* 100 # normalization to total 100
dim(norm)
#> [1] 39 18
norm1 = norm %>%
  t() %>% as.data.frame()
# head(norm1)
#数据分组计算平均值
# library("tidyverse")
head(norm1)

iris.split <- split(norm1,as.factor(map$Group))
iris.apply <- lapply(iris.split,function(x)colMeans(x))
# 组合结果
iris.combine <- do.call(rbind,iris.apply)
norm2= t(iris.combine)

#head(norm)
str(norm2)
#>  num [1:39, 1:3] 1.56e-01 3.58e-02 2.84e-06 8.69e-03 6.02e-02 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : chr [1:39] "Acidobacteria" "Actinobacteria" "Aminicenantes" "Armatimonadetes" ...
#>   ..$ : chr [1:3] "Group1" "Group2" "Group3"
norm2 = as.data.frame(norm2)

head(norm2)

x = cbind(table,norm2)
head(x)

#在加入这个文件taxonomy时，去除后面两列不相干的列
# 读取taxonomy，并添加各列名称

if (!is.null(ps@tax_table)) {
  taxonomy = as.data.frame(ggClusterNet::vegan_tax(ps))
  head(taxonomy)
  # taxonomy <- as.data.frame(tax_table(ps1))
  
  #发现这个注释文件并不适用于直接作图。
  #采用excel将其分列处理，并且删去最后一列，才可以运行
  if (length(colnames(taxonomy)) == 6) {
    colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus")
  }else if (length(colnames(taxonomy)) == 7) {
    colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus","species")
  }else if (length(colnames(taxonomy)) == 8) {
    colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus","species","rep")
  }
  # colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus")
  
  # Taxonomy排序，并筛选OTU表中存在的
  library(dplyr)
  taxonomy$id=rownames(taxonomy)
  # head(taxonomy)
  tax = taxonomy[row.names(x),]
  x = x[rownames(tax), ] # reorder according to tax
  
  if (length(colnames(taxonomy)) == 7) {
    x = x[rownames(tax), ] # reorder according to tax
    x$phylum = gsub("","",tax$phylum,perl=TRUE)
    x$class = gsub("","",tax$class,perl=TRUE)
    x$order = gsub("","",tax$order,perl=TRUE)
    x$family = gsub("","",tax$family,perl=TRUE)
    x$genus = gsub("","",tax$genus,perl=TRUE)
    # x$species = gsub("","",tax$species,perl=TRUE)
  }else if (length(colnames(taxonomy)) == 8) {
    x$phylum = gsub("","",tax$phylum,perl=TRUE)
    x$class = gsub("","",tax$class,perl=TRUE)
    x$order = gsub("","",tax$order,perl=TRUE)
    x$family = gsub("","",tax$family,perl=TRUE)
    x$genus = gsub("","",tax$genus,perl=TRUE)
    x$species = gsub("","",tax$species,perl=TRUE)
  }else if (length(colnames(taxonomy)) == 9) {
    x = x[rownames(tax), ] # reorder according to tax
    x$phylum = gsub("","",tax$phylum,perl=TRUE)
    x$class = gsub("","",tax$class,perl=TRUE)
    x$order = gsub("","",tax$order,perl=TRUE)
    x$family = gsub("","",tax$family,perl=TRUE)
    x$genus = gsub("","",tax$genus,perl=TRUE)
    x$species = gsub("","",tax$species,perl=TRUE)
    
    
  }
  
} else {
  x = x
}






res = x
head(res)

filename = paste(diffpath.1,"/","_",j,"_","DESep2_all.csv",sep = "")
write.csv(res,filename,quote = F)

diffpath = paste(path,"/diff_Manhattan/",sep = "")
dir.create(diffpath)

ps <- physeq_obj
pvalue = 0.05
lfc = 0
diffpath = diffpath 


count = ps %>% 
  ggClusterNet::vegan_otu() %>%
  t()
# create DGE list

d = edgeR::DGEList(counts=count, group= phyloseq::sample_data(ps)$Group)
d = edgeR::calcNormFactors(d)
design.mat = model.matrix(~ 0 + d$samples$group)
colnames(design.mat)=levels(as.factor(phyloseq::sample_data(ps)$Group))
d2 = edgeR::estimateGLMCommonDisp(d, design.mat)
d2 = edgeR::estimateGLMTagwiseDisp(d2, design.mat)
fit = edgeR::glmFit(d2, design.mat)

Desep_group <- as.character(levels(as.factor(phyloseq::sample_data(ps)$Group)))
Desep_group
#> [1] "Group1" "Group2" "Group3"

aaa = combn(Desep_group,2)

for (i in 1:dim(aaa)[2]) {
  # i = 1
  Desep_group = aaa[,i]
  print( Desep_group)
  group = paste(Desep_group[1],Desep_group[2],sep = "-")
  group
  BvsA <- limma::makeContrasts(contrasts =  group,levels=design.mat)#注意是以GF1为对照做的比较
  # 组间比较,统计Fold change, Pvalue
  lrt = edgeR::glmLRT(fit,contrast=BvsA)
  
  # FDR检验，控制假阳性率小于5%
  de_lrt = edgeR::decideTestsDGE(lrt, adjust.method="fdr", p.value=pvalue,lfc=lfc)#lfc=0这个是默认值
  summary(de_lrt)
  # 导出计算结果
  x=lrt$table
  x$sig=de_lrt
  
  x$sig=de_lrt
  head(x)
  #------差异结果符合otu表格的顺序
  row.names(count)[1:6]
  
  x <- cbind(x, padj = p.adjust(x$PValue, method = "fdr"))
  enriched = row.names(subset(x,sig==1))
  depleted = row.names(subset(x,sig==-1))
  x$level = as.factor(ifelse(as.vector(x$sig) ==1, "enriched",ifelse(as.vector(x$sig)==-1, "depleted","nosig")))
  x$otu = rownames(x)
  x$neglogp = -log(x$PValue)
  
  tax = ps %>% 
    ggClusterNet::vegan_tax() %>%
    as.data.frame()
  head(tax)
  x = cbind(x,tax)
  head(x)
  
  top_phylum=c("Bacteroidetes","Firmicutes","Planctomycetes","Proteobacteria","Verrucomicrobia")
  x[!(x$Phylum %in% top_phylum),]$Phylum = "Low Abundance" # no level can get value
  x$otu = factor(x$otu, levels=x$otu)   # set x order
  x$level = factor(x$level, levels=c("enriched","depleted","nosig"))
  levels(x$Phylum)=c(top_phylum,"Low Abundance")
  x = x %>% arrange(Phylum)
  head(x)
  x$otu = factor(x$otu, levels=x$otu)   
  
  # if (tem != 0) {
  #   tem = x[x$neglogp>15,] %>% nrow()
  # }
  
  FDR = min(x$neglogp[x$level=="depleted"])
  p = ggplot(x, aes(x=otu, y=neglogp, color=Phylum, size=logCPM, shape=level)) +
    geom_point(alpha=.7) + 
    geom_hline(yintercept=FDR, linetype=2, color="lightgrey") +
    scale_shape_manual(values=c(17, 25, 20))+
    scale_size(breaks=c(5, 10, 15)) +
    labs(x="OTU", y="-loge(P)") +
    theme(axis.ticks.x=element_blank(),axis.text.x=element_blank(),legend.position="top") +
    scale_color_manual(values = c(RColorBrewer::brewer.pal(9,"Set1")))
  p
  
  filename = paste(diffpath,"/",paste(Desep_group[1],Desep_group[2],sep = "_"),"Manhattan_plot.pdf",sep = "")
  ggsave(filename,p,width = 16,height = 8)
  filename = paste(diffpath,"/",paste(Desep_group[1],Desep_group[2],sep = "_"),"Manhattan_plot.png",sep = "")
  ggsave(filename,p,width = 16,height = 8,dpi = 300)
  filename = paste(diffpath,"/",paste(Desep_group[1],Desep_group[2],sep = "_"),"Manhattan_plot.svg",sep = "")
  ggsave(filename,p,width = 16,height = 8)
}
#-------------------------------------------------------------------------------------stem_diff_______________
#------------------------------------------------------------------------------------------------------------
diffpath = paste(path,"/stemp_diff/",sep = "")
dir.create(diffpath)

allgroup <- combn(unique(map$Group),2)

for (kk in 1:ncol(allgroup)) {
ps_sub <- phyloseq::subset_samples(ps,Group %in% allgroup[,kk]);ps_sub

  

Top = 100
ranks = j
method = "TMM"
test.method = "t.test"


#--门水平合并
data   = ggClusterNet::tax_glom_wt(ps_sub,ranks = phyloseq::rank_names(ps)[ranks]) %>%
  ggClusterNet::scale_micro(method = method) %>%
  ggClusterNet::filter_OTU_ps(Top = 500) %>%
  ggClusterNet::vegan_otu() %>%
  as.data.frame()
tem = colnames(data)
data$ID = row.names(data)
phyloseq::sample_data(ps)$ID <- rownames(phyloseq::sample_data(ps))
data <- data %>%
  dplyr::inner_join(as.tibble(phyloseq::sample_data(ps)),by = "ID")
data$Group = as.factor(data$Group)



if (test.method == "t.test") {
  diff <- data[,tem] %>%
    # dplyr::select_if(is.numeric) %>%
    purrr::map_df(~ broom::tidy(t.test(. ~ Group,data = data)), .id = 'var')
  
} else if(test.method == "wilcox.test"){
  diff <- data[,tem] %>%
    # dplyr::select_if(is.numeric) %>%
    purrr::map_df(~ broom::tidy(wilcox.test(. ~ Group,data = data)), .id = 'var')
  
}

diff$p.value[is.nan(diff$p.value)] = 1
diff$p.value <- p.adjust(diff$p.value,"bonferroni")
tem = diff$p.value [diff$p.value < 0.05] %>% length()
if (tem > 30) {
  diff <- diff %>% 
    dplyr::filter(p.value < 0.05) %>%
    head(30)
} else {
  diff <- diff %>% 
    # filter(p.value < 0.05) %>%
    head(30)
}

# diff <- diff %>% filter(p.value < 0.05)

# diff1$p.value <- p.adjust(diff1$p.value,"bonferroni")
# diff1 <- diff1 %>% filter(p.value < 0.05)

abun.bar <- data[,c(diff$var,"Group")] %>%
  tidyr::gather(variable,value,-Group) %>%
  dplyr::group_by(variable,Group) %>%
  dplyr::summarise(Mean = mean(value))


diff.mean <- diff[,c("var","estimate","conf.low","conf.high","p.value")]
diff.mean$Group <- c(ifelse(diff.mean$estimate >0,levels(data$Group)[1],
                            levels(data$Group)[2]))
diff.mean <- diff.mean[order(diff.mean$estimate,decreasing = TRUE),]


cbbPalette <- c("#E69F00", "#56B4E9")
abun.bar$variable <- factor(abun.bar$variable,levels = rev(diff.mean$var))


p1 <- ggplot(abun.bar,aes(variable,Mean,fill = Group)) +
  scale_x_discrete(limits = levels(diff.mean$var)) +
  coord_flip() +
  xlab("") +
  ylab("Mean proportion (%)") +
  theme(panel.background = element_rect(fill = 'transparent'),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color='black'),
        axis.line = element_line(colour = "black"),
        axis.title.x=element_text(colour='black', size=12,face = "bold"),
        axis.text=element_text(colour='black',size=10,face = "bold"),
        legend.title=element_blank(),
        # legend.text=element_text(size=12,face = "bold",colour = "black",
        #                          margin = margin(r = 20)),
        legend.position = c(-1,-0.1),
        legend.direction = "horizontal",
        legend.key.width = unit(0.8,"cm"),
        legend.key.height = unit(0.5,"cm"))

p1
for (i in 1:(nrow(diff.mean) - 1))
  p1 <- p1 + annotate('rect', xmin = i+0.5, xmax = i+1.5, ymin = -Inf, ymax = Inf,
                      fill = ifelse(i %% 2 == 0, 'white', 'gray95'))

p1
p1 <- p1 +
  geom_bar(stat = "identity",position = "dodge",width = 0.7,colour = "black") +
  scale_fill_manual(values=cbbPalette) + theme(legend.position = "bottom")
p1
diff.mean$var <- factor(diff.mean$var,levels = levels(abun.bar$variable))
diff.mean$p.value <- signif(diff.mean$p.value,3)
diff.mean$p.value <- as.character(diff.mean$p.value)

p2 <- ggplot(diff.mean,aes(var,estimate,fill = Group)) +
  theme(panel.background = element_rect(fill = 'transparent'),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color='black'),
        axis.line = element_line(colour = "black"),
        axis.title.x=element_text(colour='black', size=12,face = "bold"),
        axis.text=element_text(colour='black',size=10,face = "bold"),
        axis.text.y = element_blank(),
        legend.position = "none",
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.title = element_text(size = 15,face = "bold",colour = "black",hjust = 0.5)) +
  scale_x_discrete(limits = levels(diff.mean$var)) +
  coord_flip() +
  xlab("") +
  ylab("Difference in mean proportions (%)") +
  labs(title="95% confidence intervals")

for (i in 1:(nrow(diff.mean) - 1))
  p2 <- p2 + annotate('rect', xmin = i+0.5, xmax = i+1.5, ymin = -Inf, ymax = Inf,
                      fill = ifelse(i %% 2 == 0, 'white', 'gray95'))

p2 <- p2 +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(0.8), width = 0.5, size = 0.5) +
  geom_point(shape = 21,size = 3) +
  scale_fill_manual(values=cbbPalette) +
  geom_hline(aes(yintercept = 0), linetype = 'dashed', color = 'black')

p3 <- ggplot(diff.mean,aes(var,estimate,fill = Group)) +
  geom_text(aes(y = 0,x = var),label = diff.mean$p.value,
            hjust = 0,fontface = "bold",inherit.aes = FALSE,size = 3) +
  geom_text(aes(x = nrow(diff.mean)/2 +0.5,y = 0.85),label = "P-value (corrected)",
            srt = 90,fontface = "bold",size = 5) +
  coord_flip() +
  ylim(c(0,1)) +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank())


library(patchwork)
p <- p1 + p2 + p3 + plot_layout(widths = c(4,6,2))
p


# filename = paste(diffpath,"/",paste(allgroup[,i][1],allgroup[,i][2],sep = "_"),"stemp_P_plot.csv",sep = "")
# write.csv(diff.mean,filename)
filename_csv <- paste0(diffpath, "/", allgroup[1,kk], "_vs_", allgroup[2,kk], "_",phyloseq::rank.names(ps)[j],"_diff_abundance.csv")
write.csv(diff.mean, filename_csv, row.names = FALSE)
filename_full <- paste0(diffpath, "/", allgroup[1,kk], "_vs_", allgroup[2,kk],"_", phyloseq::rank.names(ps)[j], "_all_taxa_stats.csv")
write.csv(diff, filename_full, row.names = FALSE)

filename = paste(diffpath,"/",paste(allgroup[,kk][1],
                                    allgroup[,kk][2],sep = "_"),"_",phyloseq::rank.names(ps)[j],"stemp_plot.pdf",sep = "")
ggsave(filename,p,width = 13,height = 6)

filename = paste(diffpath,"/",paste(allgroup[,kk][1],
                                    allgroup[,kk][2],sep = "_"),"_",phyloseq::rank.names(ps)[j],"stemp_plot.jpg",sep = "")
ggsave(filename,p,width = 13,height = 6,dpi=300)
filename = paste(diffpath,"/",paste(allgroup[,kk][1],
                                    allgroup[,kk][2],sep = "_"),"_",phyloseq::rank.names(ps)[j],"stemp_plot.svg",sep = "")
ggsave(filename,p,width = 13,height = 6)
detach("package:patchwork")
}

