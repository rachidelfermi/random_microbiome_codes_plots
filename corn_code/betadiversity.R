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


path<-"/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_its.rds")
#ps <- subset_samples(ps, Plant == "Corn")

# ---- Settings ----
dist <- "bray"                 # distance for PCoA
pvalue.cutoff <- 0.05          # PERMANOVA significance threshold
plant_col <- "Plant"   
Micromet = "adonis"
type_col  <- "Type"    
method <- "PCoA"# metadata column for within-plant groups (e.g., Root, Rhizosphere)
betapath <- file.path(getwd(), "result_and_plot", "Beta_diversity", "PCoA/")
fs::dir_create(betapath)
group <- "Plant"
sample_data(ps)$Group <-  sample_data(ps)$Plant

ps1_rela = phyloseq::transform_sample_counts(ps, function(x) x / sum(x) )
ps1_rela <- prune_samples(!is.na(sample_sums(ps1_rela)), ps1_rela)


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



otu_table = as.data.frame(t(ggClusterNet::vegan_otu(ps1_rela )))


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



  # write.csv(points, file = paste0(betapath, group, "_", method,"_",methode, "_ordination_coordinates.csv"), row.names = FALSE)
  # p2 =ggplot(points, aes(x=x, y=y, fill = Group)) +
  #   geom_point(alpha=.7, size=5, pch = 21) +
  #   labs(x=paste0(method," 1 (",format(100*eig[1]/sum(eig),digits=4),"%)"),
  #        y=paste0(method," 2 (",format(100*eig[2]/sum(eig),digits=4),"%)"),
  #        title=title1, fill=group,colour=group) +
  #   stat_ellipse(linetype=2,level=0.68,aes(group=Group, colour=Group))
  # 
  # p3 = p2+ #ggrepel::geom_text_repel(aes(label=ID),size = 5 , max.overlaps = 30) +
  #   theme(
  #     legend.title = element_text(face = "bold", size = 14),  # Bold and increase legend title
  #     legend.text = element_text(face = "bold", size = 12),                 # Adjust size of legend items
  #     axis.title.y = element_text(face = "bold",size = 14), # Optional: Bold y-axis label
  #     axis.title.x = element_text(face = "bold",size = 14),
  #     axis.text.x = element_text(face = "bold",size = 14),
  #     axis.text.y = element_text(face = "bold",size = 14))
  #   
  # print(p3)
  # (optional) pick filled point shapes for each Type (21–25 are filled shapes)
  
  
  type_lvls <- levels(factor(points$Type))
  shape_vals <- c(21, 22, 24, 25, 23)[seq_along(type_lvls)]
  names(shape_vals) <- type_lvls
  
  p2 <- ggplot(points, aes(x = x, y = y, fill = Group, shape = Type)) +
    geom_point(alpha = .7, size = 5, stroke = 1.1) +  # no fixed pch; shape varies by Type
    scale_shape_manual(values = shape_vals) +
    labs(
      x = paste0(method," 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)"),
      y = paste0(method," 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)"),
      title = title1,
      fill = group,
      shape = "Type",
      colour = group
    ) +
    stat_ellipse(linetype = 2, level = 0.68, aes(group = Group, colour = Group))
  
  p3 <- p2 +
    theme(
      legend.title = element_text(face = "bold", size = 14),
      legend.text  = element_text(face = "bold", size = 12),
      axis.title.y = element_text(face = "bold", size = 14),
      axis.title.x = element_text(face = "bold", size = 14),
      axis.text.x  = element_text(face = "bold", size = 14),
      axis.text.y  = element_text(face = "bold", size = 14)
    )
  
  print(p3)
  
  # Define filename for saving
  file_name <- paste0(betapath, group, "_", 'Corn')
  
  # Save plot as JPEG
  ggsave(paste0(file_name, ".jpeg"), plot = p3, width = 10, height = 8, dpi = 300)
  
  # Save plot as SVG
  ggsave(paste0(file_name, ".svg"), plot = p3, width = 10, height = 8)
  
  # Save phyloseq object as RDS
  saveRDS(p3, paste0(file_name, ".rds"))  
  
  

