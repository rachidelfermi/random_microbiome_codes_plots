library(ggplot2)
library(tidyverse)
library(hrbrthemes)
library(microViz)
library(metacoder)
library(reshape2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)
library(knitr)
library(picante)
library(gcookbook)
library(ggClusterNet)
library(EasyStat)
library(fs)
library(ggthemes)
library(RColorBrewer)#调色板调用包
library(magrittr)
library(MicrobiotaProcess)
library(ggsignif)
library(ggtree)
library(ggtreeExtra)
library(ggstar)
library(MicrobiotaProcess)
library(ggnewscale)
library(grid)
rm(list=ls())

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

colset1 <- RColorBrewer::brewer.pal(9,"Set1")
colset2 <- RColorBrewer::brewer.pal(12,"Paired")
colset3 <- c(RColorBrewer::brewer.pal(11,"Set1"),RColorBrewer::brewer.pal(9,"Pastel1"))
colset4 = colset3

path <- "/home/bio/Genomics/dada2_github/prof_hirich_asari/hafta16sRESULTS/hafsa_roots/results"
setwd(path)
list.files(path)
getwd()




env_data <-read.csv("env_metadata.csv",sep = "\t" , check.names = FALSE)
env <- env_data %>%
  column_to_rownames(var = "SampleID") %>%
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))
#phyloseq_Lavandula_coronopifolia.rds  phyloseq_Nitraria_retusa.rds
#phyloseq_Lycium_intricatum.rds        phyloseq_Searsia_tripartita.rds
physeq_obj <- readRDS("not_merger_phyloseq/phyloseq_Searsia_tripartita.rds")
plant_name <- "Searsia_tripartita" 


gnum <- phyloseq::sample_data(ps)$Site %>% unique() %>% length()
# Remove samples with zero ASV counts
ps <- prune_samples(sample_sums(physeq_obj) > 0, physeq_obj)
sample_sizes <- sample_sums(ps)

# Compute the average sample size
avg_sample_size <- mean(sample_sizes)
cat("Average sample size:", avg_sample_size, "\n")
envRDA = env

#row.names(envRDAn) = row.names(Code_echantillon)  env$ASV_ID
#envRDAn$ASV_ID = NULL
#head(envRDAn)
#env$Sample_ID <- env$ASV_ID
res1path <- "result_and_plot/Micro_and_other_index_16s/"
dir.create(res1path, recursive = TRUE)
res1path
envRDA <-  envRDA %>% 
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))

envpath = paste(res1path,"/env_difference_plot/",sep = "")
dir.create(envpath)

map = phyloseq::sample_data(ps)

data_temp <- map %>%
  as_tibble(rownames = "SampleID") %>%
  select(SampleID, Site) %>%
  inner_join(
    env %>% as_tibble(rownames = "SampleID"),
    by = "SampleID"
  ) 
head(data_temp)
data <- data_temp %>%
  rename(group = Site)
head(data)



result = EasyStat::MuiaovMcomper2(data = data,num = c(3:ncol(data)))

FileName <- paste(envpath,"/env_different_label.csv", sep = "")
write.csv(result,FileName,sep = "")
FileName <- paste(envpath,"/env_group_index.csv", sep = "")
write.csv(data,FileName,sep = "")

result1 = EasyStat::FacetMuiPlotresultBox(data = data,
                                          num = c(3:ncol(data)),
                                          result = result,
                                          sig_show ="abc",ncol = 5 )
p1_1 = result1[[1]] + 
  mytheme1 +
  ggplot2::guides(fill = guide_legend(title = NULL)) +
  ggplot2::scale_fill_manual(values = colset1)+
  ggplot2::theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
p1_1
########################################
p1_1_1 =result1[[1]] + 
  mytheme1 +
  ggplot2::guides(fill = guide_legend(title = NULL)) +
  geom_jitter( aes(color = group),position=position_jitter(0.17), size=3, alpha=0.5)+
  labs(x="", y="")+
  facet_wrap(.~name,scales="free_y",ncol  = 3) +
  # theme_classic()+
  geom_text(aes(x=group , y=y ,label=stat)) +
  # ggplot2::scale_x_discrete(limits = axis_order) + 
  guides(color=guide_legend(title = NULL),
         shape=guide_legend(title = NULL),
         fill = guide_legend(title = NULL)
  ) +
  ggplot2::scale_fill_manual(values = colset1) +
  ggplot2::theme(
    axis.text.x = element_text( face = "bold"))
  
p1_1_1

#######################################

p1_1_2 = result1[[2]] %>% ggplot(aes(x=group , y=dd )) + 
  geom_violin(alpha=1, aes(fill=group)) +
  geom_jitter( aes(color = group),position=position_jitter(0.17), size=3, alpha=0.5)+
  labs(x="", y="")+
  facet_wrap(.~name,scales="free_y",ncol  = 3) +
  # theme_classic()+
  geom_text(aes(x=group , y=y ,label=stat)) +
  # ggplot2::scale_x_discrete(limits = axis_order) + 
  mytheme1 +
  guides(color=guide_legend(title = NULL),
         shape=guide_legend(title = NULL),
         fill = guide_legend(title = NULL)
  ) +
  ggplot2::scale_fill_manual(values = colset1)
p1_1_2

###################################
res = EasyStat::FacetMuiPlotresultBar(data = data,num = c(3:ncol(data)),result = result,sig_show ="abc",ncol = 5)
p1_2 = res[[1]]+ 
  # scale_x_discrete(limits = axis_order) +
  
  guides(color = FALSE) +
  mytheme1+ 
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1) +
  ggplot2::theme(
    axis.text.x = element_text( face = "bold"))
p1_2
#####################################
res = EasyStat::FacetMuiPlotReBoxBar(data = data,num = c(3:ncol(data)),result = result,sig_show ="abc",ncol = 5)
p1_3 = res[[1]]+ 
  # scale_x_discrete(limits = axis_order) + 
  mytheme1 + 
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1) +
  ggplot2::theme(
    axis.text.x = element_text( face = "bold"))
p1_3
#########################################################"saving"
# Save as .rds
saveRDS(p1_1,    paste0(envpath, "env_Facet_box_", plant_name, ".rds"))
saveRDS(p1_1_1,  paste0(envpath, "env_Facet_box_jitter_", plant_name, ".rds"))
saveRDS(p1_1_2,  paste0(envpath, "env_Facet_box_violin_", plant_name, ".rds"))
saveRDS(p1_2,    paste0(envpath, "env_Facet_bar_", plant_name, ".rds"))
saveRDS(p1_3,    paste0(envpath, "env_Facet_boxbar_", plant_name, ".rds"))

# Optional: save as .jpg
ggsave(paste0(envpath, "env_Facet_box_", plant_name, ".jpg"), p1_1,
       width = ((1 + gnum) * 3), height = 4 * gnum, limitsize = FALSE)

ggsave(paste0(envpath, "env_Facet_box_jitter_", plant_name, ".jpg"), p1_1_1,
       width = ((1 + gnum) * 3), height = 4 * gnum, limitsize = FALSE)

ggsave(paste0(envpath, "env_Facet_box_violin_", plant_name, ".jpg"), p1_1_2,
       width = ((1 + gnum) * 3), height = 4 * gnum, limitsize = FALSE)

ggsave(paste0(envpath, "env_Facet_bar_", plant_name, ".jpg"), p1_2,
       width = ((1 + gnum) * 3), height = 4 * gnum, limitsize = FALSE)

ggsave(paste0(envpath, "env_Facet_boxbar_", plant_name, ".jpg"), p1_3,
       width = ((1 + gnum) * 3), height = 4 * gnum, limitsize = FALSE)

####################################################environmental factors-correlation analysis

library(igraph)
library(network)
library(sna)

corpath = paste(res1path,"/env_self_cor/",sep = "")
dir.create(corpath)

ps_env = phyloseq::phyloseq(phyloseq::otu_table(as.matrix(envRDA),taxa_are_rows = F),
                            phyloseq::sample_data(ps))


result = ggClusterNet::corMicro (ps = ps_env,
                                 N = 0,
                                 r.threshold=0.9,
                                 p.threshold=0.05 )

cor = result[[1]]
dim(cor)
#> [1] 34 34
ps_net = result[[3]]
otu_table = as.data.frame(t(ggClusterNet::vegan_otu(ps_net)))
# tax_table = as.data.frame(ggClusterNet::vegan_tax(ps_net))

netClu  = data.frame(ID = row.names(cor),group = "one")
head(netClu)
########################

netClu$group = "one"
set.seed(12)
result2 = ggClusterNet::PolygonClusterG(cor = cor,node = netClu )
node = result2[[1]]

edge = ggClusterNet::edgeBuild(cor = cor,node =  node)
colnames(edge)[8] = "cor"


p1 <- ggplot() + geom_segment(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = cor ),
                              data = edge, size = 0.5,alpha = 0.6) +
  geom_point(aes(X1, X2),pch = 21, data = node, size = 3,fill = "#9ACD32") +
  ggrepel::geom_text_repel(aes(X1, X2,label = elements),pch = 21,data = node) +
  # geom_text(aes(X1, X2,label = elements),pch = 21, data = nodes) +
  scale_colour_manual(values = c("#377EB8","#E41A1C")) +
  scale_size(range = c(4, 14)) +
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  theme(panel.background = element_blank()) +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
p1
###########################save


saveRDS(p1, paste0(corpath, "env_self_cor_", plant_name, ".rds"))

# Save as .png
ggsave(paste0(corpath, "env_self_cor_", plant_name, ".png"),
       p1, width = 10, height = 9, limitsize = FALSE)
##########################################Microbial and environmental factors - co-ordination_RDA/CCA

RDApath = paste(res1path,"RDA_CCA/",sep = "")
dir.create(RDApath)

source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/rda-cca.R")

ps.rn = physeq_obj %>% filter_OTU_ps(500)

sample_data(ps.rn)$Group <-  sample_data(ps.rn)$Site 

result = RDA_CCA(ps = ps.rn,
                 otu=phyloseq::otu_table(ps.rn),
                 tax=phyloseq::tax_table(ps.rn),
                 map=phyloseq::sample_data(ps.rn),
                 env = envRDA,
                 path = RDApath,
                 chose.env = FALSE )


# Update p1
p1 <- result[[1]] +
  mytheme1 +
  scale_fill_manual(values = colset1) +
  theme(
    axis.text.x  = element_text(face = "bold", size = 10),
    axis.text.y  = element_text(face = "bold", size = 10),
    axis.title.x = element_text(face = "bold", size = 20),
    axis.title.y = element_text(face = "bold", size = 20)
  )

# View p1
p1
# Update p2
dataplot <- result[[2]]
p2 <- result[[3]] +
  mytheme1 +
  scale_fill_manual(values = colset1) +
  theme(
    axis.text.x  = element_text(face = "bold", size = 10),
    axis.text.y  = element_text(face = "bold", size = 10),
    axis.title.x = element_text(face = "bold", size = 20),
    axis.title.y = element_text(face = "bold", size = 20)
  )
# View p2
p2
aov <- result[[4]]
aov
# Save main RDA plot as .rds and .jpg
saveRDS(p1, paste0(RDApath, "/RDA_env_", plant_name, ".rds"))
ggsave(paste0(RDApath, "/RDA_env_", plant_name, ".jpg"), p1, width = 8, height = 6)

# Save dataplot table with plant name
write.table(dataplot,
            file = paste0(RDApath, "/dataplot_", plant_name, ".txt"),
            sep = "\t", col.names = NA)

# Save aov table with plant name
write.table(aov,
            file = paste0(RDApath, "/aov_", plant_name, ".txt"),
            sep = "\t", col.names = NA)

# Save labeled RDA plot as .rds and .png
saveRDS(p2, paste0(RDApath, "/RDA_envlabel_", plant_name, ".rds"))
ggsave(paste0(RDApath, "/RDA_envlabel_", plant_name, ".png"), p2,
       width = 18, height = 12)

# Run RDA-CCA explain percent
result <- RDA_CCA_explain_percent(ps = ps.rn, env.dat = envRDA)
out <- result[[1]]
wxp <- result[[2]]

# Save explanation percent tables with plant name
write.csv(out, paste0(RDApath, "/each_env_exp_percent_", plant_name, ".csv"))
write.csv(exp, paste0(RDApath, "/all_index_explain_percent_", plant_name, ".csv"))
############################################################  ############################################################  ############################################################  
############################################################  Hierarchical segmentation RDA/CCA #########################################################
############################################################  ############################################################  ############################################################  

library(rdacca.hp)
library(vegan)
library(ggClusterNet)
library(tidyverse)
hpPath = paste(res1path,"/rdacca.hp/",sep = "")
dir.create(hpPath)
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/rdacca.hp.micro.p.R")
ps <- physeq_obj

otu_samples <- phyloseq::sample_names(ps)  # or `rownames(otu_table(ps))` if needed
env_subset <- env[rownames(envRDA) %in% otu_samples, ]
env_subset <- env[match(otu_samples, rownames(env)), ]
# Here's how to drop variables with high multicollinearity using VIF:
desired_order <- c("pHW", "SOC", "EC", "P", "K", "Ca", "Fe", "pHK", "Mg", "Si", "Mn", "Al", "Ti", "SIC","P2O5")
# Reorder the columns of env_subset
env_reduced <- env_subset[, desired_order]

rdacca.hp.micro.p(
  OTU = ps %>% filter_OTU_ps(200) %>%vegan_otu() %>% as.data.frame(),
  env = env_reduced[,1:10],
  hpPath = hpPath,
  cca = F,
  dbRDA = F,
  plant_name = plant_name
)

dim(env_subset) 

#######################################################################################"
##non-restricted cluster analysis based on dmm - search for community response factors ## top drivers 
########################################################################################"

library(dplyr)
library(microbiome)
library(DirichletMultinomial)
library(reshape2)
library(magrittr)
library(ggClusterNet)

ps <- prune_samples(sample_sums(physeq_obj) > 0, physeq_obj)
ps.1 = ps %>% filter_OTU_ps(200)  # Filter the OTUs with a minimum abundance of 200

dmmPath = paste(path, "/dmm/", sep = "")  # Create path for DMM output
dir.create(dmmPath)  # Create the directory for storing DMM results

num = 3  # Set the number of models to fit
#path = dmmPath  # Set the output path

dat <- abundances(ps.1)  # Get the abundance of core species across 222 samples, with species names as rows and sample abundances as columns
count <- as.matrix(t(dat))  # Transpose the abundance data and convert it to a matrix (samples as rows, species as columns)
fit <- lapply(1:num, dmn, count = count, verbose = TRUE)  # Fit the Dirichlet Multinomial model using the sample count matrix

lplc <- sapply(fit, laplace)  # Get the Laplace approximation for the fitted models
aic <- sapply(fit, AIC)  # Calculate AIC (Akaike Information Criterion) for model selection
bic <- sapply(fit, BIC)  # Calculate BIC (Bayesian Information Criterion) for model selection

# Select the best model based on the Laplace approximation
best <- fit[[which.min(unlist(lplc))]]  # Choose the model with the smallest Laplace value
mixturewt(best)  # Get the parameters (pi and theta) of the best-fitting model

# 保存最佳模型
ass<-apply(mixture(best),1,which.max)
FileName <- paste(dmmPath,plant_name,"amm_best_model", ".csv", sep = "")
write.csv(ass, file=FileName)

for(k in seq(ncol(fitted(best)))) {
  d <- melt(fitted(best))  # "melt" is a data transformation function that converts the data from wide format to long format
  colnames(d) <- c("ASV", "cluster", "value")  # After reshaping the data, set the column names
  
  d <- subset(d, cluster == k) %>%
    # Arrange OTUs by assignment strength
    arrange(value) %>%
    mutate(ASV = factor(ASV, levels = unique(ASV))) %>%
    # The "mutate" function adds a new variable to the dataframe, and "unique" removes duplicates to extract unique values
    # The corresponding OTU is converted into a factor, showing only the most important ones  
    filter(abs(value) > quantile(abs(value), 0.8))  # Filter OTUs with value greater than the 80th percentile
  
  p <- ggplot(d, aes(x = ASV, y = value)) +
    geom_bar(stat = "identity", fill = "#9ACD32") +
    coord_flip() +  # Flip the axes
    labs(title = paste("Top drivers: community type", k)) + 
    theme_classic()
  
  #filename = paste(dmmPath, plant_name,k, '_important.pdf', sep = "")
  #ggsave(filename, p, width = 10, height = 6)  # Save the plot as a PDF
  rds_filename <- paste(dmmPath, plant_name, '_important.rds', sep = "")
  saveRDS(p, file = rds_filename)
  filename = paste(dmmPath, plant_name,'_important.jpg', sep = "")
  ggsave(filename, p, width = 10, height = 6)  # Save the plot as a JPG
}

#################################################################################################"
#####Microbial communities + Science article- Chart combination（微生物群落和环境Science组合图表）
###################################################################################################


ps <- physeq_obj
compath = paste(path,"/Conbine_env_plot/",sep = "")
dir.create(compath)

otu1 = as.data.frame(t(ggClusterNet::vegan_otu(ps)))
head(otu1)
tabOTU1 = list(bac = otu1)

#otu_samples <- phyloseq::sample_names(ps)  # or `rownames(otu_table(ps))` if needed
env_subset <- env[rownames(envRDA) %in% colnames(otu1), ]
env_subset <- env[match(colnames(otu1), rownames(env)), ]

p0 <- ggClusterNet:: MatCorPlot(env.dat = env_subset,
                                tabOTU = tabOTU1,
                                diag = FALSE,
                                range = 0.1,
                                numpoint = 21,
                                sig = TRUE,
                                siglabel = FALSE,
                                shownum = FALSE,
                                curvature = 0.1,
                                numsymbol = NULL,
                                lacx = "left",
                                lacy = "bottom",
                                p.thur = 0.05,
                                onlysig = TRUE
)
p0
FileName <- paste(compath,"Conbine_envplot", ".jpeg", sep = "")
ggsave(FileName, p0,width = 15,height = 10)# , device = cairo_pdf, family = "Song"



#--拆分开来
#--- mantel test
rep = ggClusterNet::MetalTast (env.dat = env_subset, tabOTU = tabOTU1,distance = "bray",method = "metal")
repR = rep[c(-seq(from=1,to=dim(rep)[2],by=2)[-1])]
repP = rep[seq(from=1,to=dim(rep)[2],by=2)]
head( repR)

mat = cbind(repR,repP)
head(mat)


FileName <- paste(compath,"Conbine_envplot_data", ".csv", sep = "")
write.csv(mat,FileName)


result <- ggClusterNet::Miccorplot(data = env_subset,
                                   method.cor = "spearman",
                                   cor.p = 0.05,
                                   x = F,
                                   y = F,
                                   diag = T,
                                   lacx = "left",
                                   lacy = "bottom",
                                   sig = T,
                                   siglabel = F,
                                   shownum = F,
                                   numpoint = 21,
                                   numsymbol = NULL
)

p1 <- result[[1]]
p1 <- p1 + scale_fill_distiller(palette="PRGn")
p1
FileName <- paste(compath,plant_name,"_envCorplot", ".jpeg", sep = "")
ggsave(FileName, p1,width = 15,height = 10)
##########################################################################################################
########### relation taxa env 
##########################################################################################################

env_data <-read.csv("env_metadata.csv",sep = "\t" , check.names = FALSE)
env <- env_data %>%
  column_to_rownames(var = "SampleID") %>%
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))


# Remove samples with zero ASV counts
ps <- prune_samples(sample_sums(physeq_obj) > 0, physeq_obj)

envRDA = env


cor_env_ggcorplot <- function(
    env1 = env1,
    env2 = env2,
    label =  T,
    col_cluster = T,
    row_cluster = T,
    method = "spearman",
    r.threshold=0.6,
    p.threshold=0.05,
    theme.size = 10
    
){
  
  if (dim(env2)[2] == 1) {
    env2 = env2
  } else {
    env2 <- env2[match(row.names(env1),row.names(env2)),]
  }
  
  env0 <- cbind(env1,env2)
  occor = psych::corr.test(env0,use="pairwise",method=method,adjust="fdr",alpha=.05)
  occor.r = occor$r
  occor.p = occor$p
  
  occor.r[occor.p > p.threshold&abs(occor.r) < r.threshold] = 0
  
  head(env0)
  # data[data > 0.3]<-0.3
  #drop gene column as now in rows
  
  if (col_cluster) {
    clust <- hclust(dist(env1 %>% as.matrix()%>% t())) # hclust with distance matrix
    ggtree_plot <- ggtree::ggtree(clust)
  }
  if (row_cluster) {
    v_clust <- hclust(dist(env2 %>% as.matrix() %>% t()))
    ggtree_plot_col <- ggtree::ggtree(v_clust) + ggtree::layout_dendrogram()
  }
  
  
  occor.r = as.data.frame(occor.r)
  
  if (dim(env2)[2] == 1) {
    
    data <- occor.r[colnames(env1),colnames(env2)]
    data = data.frame(row.names = colnames(env1),data)
    colnames(data) = colnames(env2)
    data$id = row.names(data)
  } else {
    data <- occor.r[colnames(env1),colnames(env2)]
    data$id = row.names(data)
  }
  
  
  
  pcm = reshape2::melt(data, id = c("id"))
  head(pcm)
  occor.p = as.data.frame(occor.p)
  
  if (dim(env2)[2] == 1) {
    
    data <- occor.p[colnames(env1),colnames(env2)]
    data = data.frame(row.names = colnames(env1),data)
    colnames(data) = colnames(env2)
    data$id = row.names(data)
  } else {
    data <- occor.p[colnames(env1),colnames(env2)]
    data$id = row.names(data)
    
  }
  
  
  pcm2 = reshape2::melt(data, id = c("id"))
  head(pcm2)
  colnames(pcm2)[3] = "p"
  
  pcm2$lab = pcm2$p 
  pcm2$lab[pcm2$lab < 0.001] = "**"
  pcm2$lab[pcm2$lab < 0.05] = "*"
  pcm2$lab[pcm2$lab >= 0.05] = ""
  pcm3 = pcm %>% left_join(pcm2)
  
  
  p1 = ggplot(pcm3, aes(y = id, x = variable)) + 
    # geom_point(aes(size = value,fill = value), alpha = 0.75, shape = 21) + 
    geom_tile(aes(size = value,fill = value))+
    scale_size_continuous(limits = c(0.000001, 100), range = c(2,25), breaks = c(0.1,0.5,1)) + 
    geom_text(aes(label = lab)) +
    labs( y= "", x = "", size = "Relative Abundance (%)",  fill = method)  + 
    # scale_fill_manual(values = colours, guide = FALSE) + 
    scale_x_discrete(limits = rev(levels(pcm$variable)))  + 
    scale_y_discrete(position = "right") +
    scale_fill_gradientn(colours =colorRampPalette(c("#377EB8","#F7F4F9","#E41A1C"))(60)) +
    theme(
      panel.background=element_blank(),
      panel.grid=element_blank(),
      axis.text.x = element_text(colour = "black",size = theme.size,angle = 60,vjust = 1,hjust = 1)
    )
  p1 = p1 + guides(size = "none")
  
  p2 = ggplot(pcm3, aes(y = id, x = variable)) + 
    geom_point(aes(size = value,fill = value), alpha = 0.80, shape = 21) + 
    scale_size_continuous(limits = c(0.000001, 100), range = c(2,25), breaks = c(0.1,0.5,1)) + 
    geom_text(aes(label = lab)) +
    labs( y= "", x = "", size = "Relative Abundance (%)", fill = method)  + 
    # scale_fill_manual(values = colours, guide = FALSE) + 
    scale_x_discrete(limits = rev(levels(pcm$variable)))  + 
    scale_y_discrete(position = "right")  +
    scale_fill_gradientn(colours =colorRampPalette(c("#377EB8","#F7F4F9","#E41A1C"))(60))  +
    theme(
      panel.background=element_blank(),
      panel.grid=element_blank(),
      axis.text.x = element_text(colour = "black",size = theme.size,angle = 60,vjust = 1,hjust = 1)
    )
  
  if (col_cluster) {
    p1 <- p1  %>%
      aplot::insert_left(ggtree_plot, width=.2) 
    p2 <- p2  %>%
      aplot::insert_left(ggtree_plot, width=.2) 
  }
  
  if (label) {
    p1 <- p1  %>%
      aplot::insert_top(ggtree_plot_col, height=.1)
    p2 <- p2  %>%
      aplot::insert_top(ggtree_plot_col, height=.1)
  }
  return(list(p1,p2))
}




heatpath = paste(path,"/cor_env_heapmap_boplot/",sep = "")
dir.create(heatpath)
# library(sna)
# library(igraph)

#---提取门水平
jj = 6
tran = TRUE
Top = 100


for (jj in 2:2) {
  psdata <- ggClusterNet::tax_glom_wt(ps = ps,ranks = jj)
  
  if (tran) {
    psdata = psdata %>%
      phyloseq::transform_sample_counts(function(x) {x/sum(x)})
  }
  
  
  otu = phyloseq::otu_table(psdata)
  tax = phyloseq::tax_table(psdata)
  
  if (dim(otu)[1] < Top) {
    top10 <- otu[names(sort(rowSums(otu), decreasing = TRUE)[1:dim(otu)[1]]),]
    top10 = t(top10)
  } else {
    top10 <- otu[names(sort(rowSums(otu), decreasing = TRUE)[1:Top]),]
    top10 = t(top10)
  }
  head(top10)
  
  
  result = cor_env_ggcorplot(
    env1 = envRDA,
    env2 = top10,
    label =  TRUE,
    col_cluster = TRUE,
    row_cluster = TRUE,
    method = "spearman",
    r.threshold= 0,
    p.threshold= 0
  )
  
  
  
  p1 <- result[[1]] 
  p1
  p2 <- result[[2]]
  p2
  
  hei = 8#dim(env)[2]/1
  wid = Top/10 +jj
  
  filename = paste(heatpath,Top,"_",jj,"_",plant_name,"_","abundacne_OTU.csv",sep = "")
  write.csv(top10,filename)
  
  # filename = paste(heatpath,"/",jj,plant_name,"ggheatmap.pdf",sep = "")
  # ggsave(filename,p1,width = wid,height = hei, limitsize = FALSE)
  # filename = paste(heatpath,"/",jj,plant_name,"ggbubble.pdf",sep = "")
  # ggsave(filename,p2,width = wid,height = hei, limitsize = FALSE)
  rds_filename <- paste(heatpath, "/", jj, plant_name, "ggheatmap.rds", sep = "")
  saveRDS(p1, file = rds_filename)
  
  filename = paste(heatpath,"/",jj,plant_name,"ggheatmap.jpg",sep = "")
  ggsave(filename,p1,width = wid,height = hei, limitsize = FALSE)
  #filename = paste(heatpath,"/",jj,plant_name,"ggbubble.jpg",sep = "")
  #ggsave(filename,p2,width = wid,height = hei, limitsize = FALSE)
  
}

