# Data wrangling
library(tidyverse)
library(magrittr)
library(fs)
# Phyloseq & ecology
library(phyloseq)
library(vegan)
# Stats & comparisons
library(EasyStat)             # MuiaovMcomper2()
library(ggsignif)             # significance annotations
# Plotting & themes
library(ggClusterNet)         # vegan_otu(), ordination wrappers
library(ggtree); library(ggtreeExtra)
library(ggstar); library(ggnewscale)
library(RColorBrewer)

#-设定两个所用主题
mytheme1 = ggplot2::theme_bw() + ggplot2::theme(
  panel.background=  ggplot2::element_blank(),
  panel.grid=  ggplot2::element_blank(),
  legend.position="right",
  legend.title =  ggplot2::element_blank(),
  legend.background= ggplot2::element_blank(),
  legend.key= ggplot2::element_blank(),
  plot.title =  ggplot2::element_text(vjust = -8.5,hjust = 0.1),
  axis.title.y =  ggplot2::element_text(colour = "black"),
  axis.title.x = ggplot2::element_text(),
  axis.text =  ggplot2::element_text(),
  axis.text.x =  ggplot2::element_text(),
  axis.text.y =  ggplot2::element_text(),
  legend.text =  ggplot2::element_text()
)


mytheme2 = ggplot2::theme_bw() + ggplot2::theme(
  panel.background=  ggplot2::element_blank(),
  panel.grid=  ggplot2::element_blank(),
  legend.position="right",
  
  legend.title =  ggplot2::element_blank(),
  legend.background=  ggplot2::element_blank(),
  legend.key= ggplot2::element_blank(),
  plot.title =  ggplot2::element_text(vjust = -8.5,hjust = 0.1),
  axis.title.y =  ggplot2::element_text(),
  axis.title.x = ggplot2::element_text(),
  axis.text =  ggplot2::element_text(),
  axis.text.x =  ggplot2::element_text(angle = 90),
  axis.text.y =  ggplot2::element_text(),
  legend.text =  ggplot2::element_text()
)


#---扩增子环境布置
colset1 <- RColorBrewer::brewer.pal(9,"Set1")
colset2 <- RColorBrewer::brewer.pal(12,"Paired")
colset3 <- c(RColorBrewer::brewer.pal(11,"Set1"),RColorBrewer::brewer.pal(9,"Pastel1"))
colset4 = colset3




####################################################################################
#
#
#code start alpha 
#
#
#####################################################################################

path<-"/home/bio/Genomics/dada2_github/melvin/family" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_mammal.rds")
result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
res1path <- paste(result_path,"/Base_diversity",sep = "")
fs::dir_create(res1path)

list.files()
group <- "Campaign"
sample_data(ps)$Group <- sample_data(ps)[[group]]
sample_data(ps)$Group <- trimws(sample_data(ps)$Group)
phyloseq::sample_data(ps)$Group %>%unique()
physeq_obj <- subset_samples(ps, Group %in% c("Mara River", "Akagera NP"))

# otu_table(physeq_obj)

# Confirm unique values
unique(sample_data(physeq_obj)$Group)
####################################################################
sample_sums(physeq_obj)

physeq_obj <- prune_samples(sample_sums(physeq_obj) > 20, physeq_obj)
# Count samples per Campaign after filtering/rarefaction
table(sample_data(physeq_obj)$Group)


#---------多种指标alpha多样性分析加出图-标记显著性


#" "Rhizosphere" "Control"     "Roots"       "Bulk Soil"  
methode <- "mammal"
alppath = paste(res1path,"/alpha_",methode,"/",sep = "")
dir.create(alppath)
betapath = paste(res1path,"/beta_",methode,"/",sep = "")
dir.create(betapath)
ps <- physeq_obj
# if (methode == "all" || methode == "" || methode == "Type"  ) {
#   ps <- physeq_obj
# } else {
#   physeq_sub <- subset_samples(physeq_obj, Type == methode)
#   ps <- physeq_sub
# }

phyloseq::sample_data(ps)$Group %>%unique()
axis_order =  phyloseq::sample_data(ps)$Group %>%unique();axis_order
#> [1] "Group1" "Group2" "Group3"
#> 

# Get the minimum sample size (number of reads in the smallest sample)
samplesize = min(phyloseq::sample_sums(ps))
# Print a comment and the value
cat("Minimum sample size across all samples is:", samplesize, "\n")

if (samplesize == 0) {
  print("0 number sequence of some samples")
  print("median number were used")
  ps11  = phyloseq::rarefy_even_depth(ps,sample.size = samplesize)
} else{
  ps11  = phyloseq::rarefy_even_depth(ps,sample.size = samplesize)
}

mapping = phyloseq::sample_data(ps11)
ps11 = phyloseq::filter_taxa(ps11, function(x) sum(x ) >0 , TRUE); ps11

colnames(mapping) = gsub(group,"AA", colnames(mapping))

mapping$Group = mapping$AA
mapping$Group = as.factor(mapping$Group)
# mapping$Group 

count = as.data.frame(t(ggClusterNet::vegan_otu(ps11)))

alpha=vegan::diversity(count, "shannon")

x = t(count) ##转置，行为样本，列为OTU
# head(x)

Shannon = vegan::diversity(x)  ##默认为shannon
Shannon

Inv_Simpson <- vegan::diversity(x, index = "invsimpson")
Inv_Simpson

Simpson     = vegan::diversity(x, index = "simpson")    # Classical Simpson (1 - sum(p^2))
Simpson
#计算OTU数量
S <- vegan::specnumber(x);S  ##每个样本物种数。等价于S2 = rowSums(x>0)

S2 = rowSums(x>0)

#多样性指标：均匀度Pielou_evenness，Simpson_evenness
Pielou_evenness <- Shannon/log(S)
Simpson_evenness <- Inv_Simpson/S
est <- vegan::estimateR(x)
est <- vegan::estimateR(x)
Richness <- est[1, ]
Chao1 <- est[2, ]
ACE <- est[4, ]
report = cbind(Shannon,Simpson, Inv_Simpson, Pielou_evenness, Simpson_evenness,
               Richness, Chao1,ACE) 
head(report)


alp = merge(mapping,report , by="row.names",all=F)

index = c("Shannon","Simpson","Inv_Simpson","Pielou_evenness","Simpson_evenness" ,"Richness" ,"Chao1","ACE" )
#--多种组合alpha分析和差异分析出图
index= alp
# head(index)

#--提取三个代表指标作图
sel = c(match("Shannon",colnames(index)),match("Simpson",colnames(index)),match("Richness",colnames(index)),match("Chao1",colnames(index)))
#sel = c(match("Shannon",colnames(index)),match("Richness",colnames(index)))
data = cbind(data.frame(ID = 1:length(index$Group),group = index$Group),index[sel])
# head(data)
colnames(data)
result = EasyStat::MuiaovMcomper2(data = data,num = c(3:6))

##############################################################################
#############################saved the p values ###########################################
# Define your diversity metrics vector

metrics <- c("Shannon", "Inv_Simpson", "Pielou_evenness", "Simpson_evenness", "Richness", "Chao1", "ACE")

# Create an empty data frame to store the overall ANOVA p-values
pval_table <- data.frame(Metric = character(), Overall_p = numeric(), stringsAsFactors = FALSE)

# Loop through each metric and perform ANOVA with Group as the predictor
for (metric in metrics) {
  # Build the formula dynamically, e.g., Shannon ~ Group
  formula <- as.formula(paste(metric, "~ Group"))
  
  # Run the ANOVA
  mod <- aov(formula, data = alp)
  
  # Extract the ANOVA summary
  mod_summary <- summary(mod)
  
  # Extract the p-value for the Group effect (it appears in the row named "Group")
  overall_p <- mod_summary[[1]]["Group", "Pr(>F)"]
  
  # Append the metric and its p-value to the table
  pval_table <- rbind(pval_table, data.frame(Metric = metric, Overall_p = overall_p))
}

# Define the output file path (adjust 'alppath' as needed)
FileName_overall <- paste0(alppath,"/alpha_diversity_",gsub(" ", "", methode),"_",gsub(" ", "", group) ,"_overall_pvalues.csv")

# Save the overall p-values to a CSV file
write.csv(pval_table, FileName_overall, row.names = FALSE)
print("Overall p-values saved:")
print(pval_table)

# --- Optional: Compute pairwise comparisons using Tukey's HSD ---
# Create an empty list to store Tukey HSD results for each metric
tukey_results_list <- list()

for (metric in metrics) {
  formula <- as.formula(paste(metric, "~ Group"))
  mod <- aov(formula, data = alp)
  
  # Run Tukey's Honest Significant Difference test
  tukey_result <- TukeyHSD(mod, conf.level = 0.95)
  
  # Store the Tukey result for the current metric
  tukey_results_list[[metric]] <- tukey_result
  
  # Optionally, you can write each result to a CSV file:
  tukey_df <- as.data.frame(tukey_result$Group)
  tukey_file <- tukey_file <- paste0(alppath,"TukeyHSD_",gsub(" ", "", methode),"_",gsub(" ", "", group),"_",gsub(" ", "", metric),".csv")
  write.csv(tukey_df, tukey_file, row.names = TRUE)
  message("Tukey HSD results for ", metric, " saved to ", tukey_file)
}

# Now 'tukey_results_list' contains all the pairwise comparisons for further inspection if needed.

########################################################################## print(unique(data$group))
result1 = EasyStat::FacetMuiPlotresultBox(data = data,num = c(3:6),
                                          result = result,
                                          sig_show ="abc",ncol = 2 )
p1_1 = result1[[1]] + 
  ggplot2::scale_x_discrete(limits = axis_order) + 
  mytheme1 +
  ggplot2::guides(fill = guide_legend(title = group, 
                                     title.theme = element_text(size = 14, face = "bold"))) +  # Add and style legend title
  ggplot2::scale_fill_manual(values = colset3) +
  ggplot2::theme(axis.text.x = element_text(angle = 50 , hjust = 1.0, vjust = 1, face = "bold", color = "black" ,size=12))

p1_1

# Define filename for saving
file_name <- paste0(alppath,group,"_", methode, "_boxplot")
# Save plot as JPEG
ggsave(paste0(file_name, ".jpeg"), plot = p1_1, width = 10, height = 8, dpi = 300)
ggsave(paste0(file_name, ".svg"), plot = p1_1, width = 10, height = 8)

# Save phyloseq object as RDS
saveRDS(p1_1, paste0(file_name, ".rds"))

p1_2 = result1[[2]] %>% 
  ggplot(aes(x = group, y = dd)) + 
  geom_violin(alpha = 1, aes(fill = group)) +
  geom_jitter(aes(color = group), position = position_jitter(0.17), size = 3, alpha = 0.5) +
  labs(x = "", y = "") +
  facet_wrap(.~name, scales = "free_y", ncol = 2) +
  geom_text(aes(x = group, y = y, label = stat)) +
  ggplot2::scale_x_discrete(limits = axis_order) + 
  mytheme1 +
  # Remove title for color and shape, and only add the title for fill
  guides(color = "none",   # Remove color legend
         shape = "none",   # Remove shape legend
         fill = guide_legend(title = group, 
                             title.theme = element_text(size = 14, face = "bold"))
  ) +
  ggplot2::scale_fill_manual(values = colset1)+
  ggplot2::theme(axis.text.x = element_text(angle = 45 , hjust = 1.0, vjust = 1, face = "bold", color = "black",size=12))

p1_2

# Define filename for saving
file_name <- paste0(alppath,group,"_", methode, "_violen")
# Save plot as JPEG
ggsave(paste0(file_name, ".jpeg"), plot = p1_2, width = 10, height = 8, dpi = 300)
ggsave(paste0(file_name, ".svg"), plot = p1_2, width = 10, height = 8)
# Save phyloseq object as RDS
saveRDS(p1_2, paste0(file_name, ".rds"))
######################################################"
###########################################################"
########################################################"
############################################################
##########################################################


dist = "bray"
method ="PCoA"
Micromet = "adonis"
pvalue.cutoff = 0.05
pair=TRUE
#sample_data(ps)$Group <-  sample_data(ps)$Compartment
# 求取相对丰度#----
ps1_rela = phyloseq::transform_sample_counts(ps, function(x) x / sum(x) )
ps1_rela <- prune_samples(!is.na(sample_sums(ps1_rela)), ps1_rela)

# 排序方法选择#----
#---------如果选用DCA排序
if (method == "DCA") {
  # method = "DCA"
  ordi = phyloseq::ordinate(ps1_rela, method=method, distance=dist)
  #提取样本坐标
  points = ordi$rproj[,1:2]
  colnames(points) = c("x", "y") #命名行名
  #提取特征值
  eig = ordi$evals^2
}

#---------CCA排序#----
if (method == "CCA") {
  # method = "CCA"
  ordi = phyloseq::ordinate(ps1_rela, method=method, distance=dist)
  #样本坐标,这里可选u或者v矩阵
  points = ordi$CA$v[,1:2]
  colnames(points) = c("x", "y") #命名行名
  #提取特征值
  eig = ordi$CA$eig^2
}

#---------RDA排序#----
if (method == "RDA") {
  # method ="RDA"
  ordi = phyloseq::ordinate(ps1_rela, method=method, distance=dist)
  #样本坐标,这里可选u或者v矩阵
  points = ordi$CA$v[,1:2]
  colnames(points) = c("x", "y") #命名行名
  #提取特征值
  eig = ordi$CA$eig
}

#---------DPCoA排序#----
# 不用做了，不选择这种方法了，这种方法运行太慢了

#---------MDS排序#----
if (method == "MDS") {
  # method = "MDS"
  # ordi = ordinate(ps1_rela, method=ord_meths[i], distance=dist)
  ordi = phyloseq::ordinate(ps1_rela, method=method, distance=dist)
  #样本坐标
  points = ordi$vectors[,1:2]
  colnames(points) = c("x", "y") #命名行名
  #提取解释度
  eig = ordi$values[,1]
}

#---------PCoA排序#----
if (method == "PCoA") {
  # method = "PCoA"
  
  unif = phyloseq::distance(ps1_rela , method=dist, type="samples")
  #这里请记住pcoa函数
  pcoa = stats::cmdscale(unif, k=2, eig=T) # k is dimension, 3 is recommended; eig is eigenvalues
  points = as.data.frame(pcoa$points) # 获得坐标点get coordinate string, format to dataframme
  colnames(points) = c("x", "y") #命名行名
  eig = pcoa$eig
}

#----PCA分析#----

otu_table = as.data.frame(t(ggClusterNet::vegan_otu(ps1_rela )))
# head(otu_table)
# method = "PCA"
if (method == "PCA") {
  otu.pca = stats::prcomp(t(otu_table), scale.default = TRUE)
  #提取坐标
  points = otu.pca$x[,1:2]
  colnames(points) = c("x", "y") #命名行名
  # #提取荷载坐标
  # otu.pca$rotation
  # 提取解释度,这里提供的并不是特征值而是标准差，需要求其平方才是特征值
  eig=otu.pca$sdev
  eig=eig*eig
}

# method = "LDA"
#---------------LDA排序#----
if (method == "LDA") {
  #拟合模型
  # library(MASS)
  data = t(otu_table)
  # head(data)
  data = as.data.frame(data)
  # data$ID = row.names(data)
  data = scale(data, center = TRUE, scale = TRUE)
  dim(data)
  data1 = data[,1:10]
  map = as.data.frame(sample_data(ps1_rela))
  model = MASS::lda(data, map$Group)
  
  # 提取坐标
  ord_in = model
  axes = c(1:2)
  points = data.frame(predict(ord_in)$x[, axes])
  colnames(points) = c("x", "y") #命名行名
  # 提取解释度
  eig= ord_in$svd^2
}

#---------------NMDS排序#----
# method = "NMDS"

if (method == "NMDS") {
  #---------如果选用NMDS排序
  # i = 5
  # dist = "bray"
  ordi = phyloseq::ordinate(ps1_rela, method=method, distance=dist)
  #样本坐标,
  points = ordi$points[,1:2]
  colnames(points) = c("x", "y") #命名行名
  #提取stress
  stress = ordi$stress
  stress= paste("stress",":",round(stress,2),sep = "")
}


#---------------t-sne排序#----
# method = "t-sne"
if (method == "t-sne") {
  data = t(otu_table)
  # head(data)
  data = as.data.frame(data)
  # data$ID = row.names(data)
  #
  data = scale(data, center = TRUE, scale = TRUE)
  
  dim(data)
  map = as.data.frame(sample_data(ps1_rela))
  # row.names(map)
  #---------tsne
  # install.packages("Rtsne")
  # library(Rtsne)
  
  tsne = Rtsne::Rtsne(data,perplexity = 3)
  
  # 提取坐标
  points = as.data.frame(tsne$Y)
  row.names(points) =  row.names(map)
  colnames(points) = c("x", "y") #命名行名
  stress= NULL
}


#----差异分析#----


#----整体差异分析#----
g = sample_data(ps)$Group %>% unique() %>% length()
n = sample_data(ps)$Group%>% length()
o = n/g

source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/MicroTest.R")
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/pairMicroTest.R")



if (o >= 3) {
  title1 = MicroTest(ps = ps1_rela, Micromet = Micromet, dist = dist)
  title1
} else{
  title1 = NULL
}
#> [1] "Adonis:R 0.364 p: 0.001"



if (F) {
  #----两两比较#----
  pairResult = pairMicroTest(ps = ps1_rela, Micromet = Micromet, dist = dist)
  
} else {
  pairResult = "no result"
}


#----绘图#----
map = as.data.frame(phyloseq::sample_data(ps1_rela))
map$Group = as.factor(map$Group)
colbar = length(levels(map$Group))

points = cbind(points, map[match(rownames(points), rownames(map)), ])
# head(points)
points$ID = row.names(points)


if (method %in% c("DCA", "CCA", "RDA",  "MDS", "PCoA","PCA","LDA")) {
  write.csv(points, file = paste0(betapath, group, "_", method,"_",methode, "_ordination_coordinates.csv"), row.names = FALSE)
  p2 =ggplot(points, aes(x=x, y=y, fill = Group)) +
    geom_point(alpha=.7, size=5, pch = 21) +
    labs(x=paste0(method," 1 (",format(100*eig[1]/sum(eig),digits=4),"%)"),
         y=paste0(method," 2 (",format(100*eig[2]/sum(eig),digits=4),"%)"),
         title=title1, fill=group,colour=group) +
    stat_ellipse(linetype=2,level=0.68,aes(group=Group, colour=Group))

  p3 = p2+ #ggrepel::geom_text_repel(aes(label=ID),size = 5 , max.overlaps = 30) +
    theme(
      legend.title = element_text(face = "bold", size = 14),  # Bold and increase legend title
      legend.text = element_text(face = "bold", size = 12),                 # Adjust size of legend items
      axis.title.y = element_text(face = "bold",size = 14), # Optional: Bold y-axis label
      axis.title.x = element_text(face = "bold",size = 14),
      axis.text.x = element_text(face = "bold",size = 14),
      axis.text.y = element_text(face = "bold",size = 14))

  print(p3)
  # (optional) pick filled point shapes for each Type (21–25 are filled shapes)
 
  
  # Define filename for saving
  file_name <- paste0(betapath, group, "_", methode)
  
  # Save plot as JPEG
  ggsave(paste0(file_name, ".jpeg"), plot = p3, width = 10, height = 8, dpi = 300)
  
  # Save plot as SVG
  ggsave(paste0(file_name, ".svg"), plot = p3, width = 10, height = 8)
  
  # Save phyloseq object as RDS
  saveRDS(p3, paste0(file_name, ".rds"))  
  

}
###########################################################################################"
###########################################################################################"
###########################################################################################"

