library(phyloseq)
library(igraph)
library(network)
library(sna)
library(tidyverse)
library(ggClusterNet)
library(Biostrings)
path <- "/home/bio/Genomics/dada2_github/bulbul/results/new_16s"
setwd(path)
list.files()

result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
res1path <- paste(result_path,"/hub_taxa",sep = "")
fs::dir_create(res1path)

list.files()

ps = base::readRDS("physeq_obj_16S.rds")
ps <- subset_samples(ps, Type == "Rhizosphere")
sample_data(ps)$group <- sample_data(physeq_obj)$Type
result = corMicro(ps = ps,
                  N = 1000,
                  method.scale = "TMM",
                  r.threshold=0.8,
                  p.threshold=0.05,
                  method = "spearman"
                  )


#--提取相关矩阵
cor = result[[1]]
head(cor)

#-网络中包含的OTU的phyloseq文件提取
ps_net = result[[3]]
#-导出otu表格
otu_table = ps_net %>% 
  vegan_otu() %>%
  t() %>%
  as.data.frame()

result4 = nodeEdge(cor = cor)
#提取变文件
edge = result4[[1]]
#--提取节点文件
node = result4[[2]]
igraph  = igraph::graph_from_data_frame(edge, directed = FALSE, vertices = node)
res = ZiPiPlot(igraph = igraph,method = "cluster_fast_greedy")
p <- res[[1]]
p
role_df <- res[[2]]
table(role_df$roles)

###############################################################################################################

 ps1 = base::readRDS("physeq_obj_ITS.rds")
sample_data(ps1)$group <- sample_data(physeq_obj)$Type
sample_data(ps1)$Group <- sample_data(physeq_obj)$Type
############打包输出⽹络中的结果############
path1 = "./result_micro_R/"
dir.create(path1)

result11 = network.2(ps = ps1,
                        N = 1000, 
                        layout_net = "model_Gephi.2", 
                        r.threshold=0.6,
                        p.threshold=0.01,
                        label = TRUE,
                        path = path1, 
                        lab = "Genus", 
                        zipi = TRUE 
                     )
####################################################################################################
#---细菌和真菌OTU网络-域网络-二分网络#-------
# 仅仅关注细菌和真菌之间的相关，不关注细菌内部和真菌内部相关
psITS = base::readRDS("physeq_obj_ITS.rds")
ps16s = base::readRDS("/home/bio/Genomics/dada2_github/bulbul/results/new_16s/physeq_obj_16S.rds")
Envnetplot<- paste("./16S_ITS_network",sep = "")
dir.create(Envnetplot)

tax_table(psITS) <- tax_table(psITS)[, 1:6]
#--细菌和真菌ps对象中的map文件要一样
ps.merge <- ggClusterNet::merge16S_ITS(ps16s = ps16s,
                                       psITS = psITS,
                                       N16s = 800,
                                       NITS = 800
)
phyloseq::sample_data(ps.merge)$Group <- phyloseq::sample_data(ps.merge)$Type
ps.merge

map =  phyloseq::sample_data(ps.merge)

head(map)
map$Group = "one"
phyloseq::sample_data(ps.merge) <- map

data =  data.frame(ID = c("fun_ASV_205","fun_ASV_316","fun_ASV_118"),
                   c("Coremode","Coremode","Coremode"))

# source("F:/Shared_Folder/Function_local/R_function/my_R_packages/ggClusterNet/R/corBionetwork2.R")

result <- corBionetwork(ps = ps.merge,
                        N = 0,
                        lab = data,
                        r.threshold = 0.8, # 相关阈值
                        p.threshold = 0.05,
                        group = "Group",
                        # env = data1, # 环境指标表格
                        # envGroup = Gru,# 环境因子分组文件表格
                        # layout = "fruchtermanreingold",
                        path = Envnetplot,# 结果文件存储路径
                        fill = "Genus", # 出图点填充颜色用什么值
                        size = "igraph.degree", # 出图点大小用什么数据
                        scale = TRUE, # 是否要进行相对丰度标准化
                        bio = TRUE, # 是否做二分网络
                        zipi = T, # 是否计算ZIPI
                        step = 100, # 随机网络抽样的次数
                        width = 12,
                        label = TRUE,
                        height = 10,
                        big = TRUE,
                        select_layout = TRUE,
                        layout_net = "model_maptree2",
                        clu_method = "cluster_fast_greedy"
                        
                        
)

tem <- model_maptree(cor =result[[5]],
                     method = "cluster_fast_greedy",
                     seed = 12
)
node_model = tem[[2]]
head(node_model)

p = result[[1]]
p
# 全部样本网络参数比对
data = result[[2]]

plotname1 = paste(Envnetplot,"/network_all.pdf",sep = "")
ggsave(plotname1, p,width = 20,height = 19)
tablename <- paste(Envnetplot,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
tablename <- paste(Envnetplot,"/node_model_imformation",".csv",sep = "")
write.csv(node_model,tablename)

tablename <- paste(Envnetplot,"/nodeG_plot",".csv",sep = "")
write.csv(result[[4]],tablename)
tablename <- paste(Envnetplot,"/edge_plot",".csv",sep = "")
write.csv(result[[3]],tablename)
tablename <- paste(Envnetplot,"/cor_matrix",".csv",sep = "")
write.csv(result[[5]],tablename)


node_table <- result[[4]]  # Usually contains: ID, Zi, Pi, module, etc.
colnames(node_table)[1:2] <- c("Zi", "Pi")

head(node_table)
colnames(node_table)
node_table$role <- with(node_table, ifelse(Zi >= 2.5 & Pi >= 0.62, "Network Hub",
                                           ifelse(Zi >= 2.5 & Pi < 0.62, "Module Hub",
                                                  ifelse(Zi < 2.5 & Pi >= 0.62, "Connector", "Peripheral"))))
table(node_table$role)
length(unique(node_table$group))  # or node_table$module
hub_nodes <- subset(node_table, role %in% c("Module Hub", "Network Hub"))
hub_ids <- hub_nodes$ID

cor_matrix <- result[[5]]  # correlation matrix
cor_sub <- cor_matrix[hub_ids, hub_ids]  # keep only hubs

cor_matrix <- result[[5]]  # correlation matrix
cor_sub <- cor_matrix[hub_ids, hub_ids]  # keep only hubs


library(igraph)

# Convert correlation matrix to adjacency matrix
adj_mat <- abs(cor_sub) > 0  # or use a threshold
g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)

# Add node attributes
V(g)$name <- rownames(cor_sub)
V(g)$role <- hub_nodes$role[match(V(g)$name, hub_nodes$ID)]
V(g)$module <- hub_nodes$group[match(V(g)$name, hub_nodes$ID)]

# Color by role
role_colors <- c("Module Hub" = "blue", "Network Hub" = "red")
plot(g, vertex.color = role_colors[V(g)$role], vertex.label = NA)

write.csv(node_table, "hub_taxa_roles.csv", row.names = FALSE)




