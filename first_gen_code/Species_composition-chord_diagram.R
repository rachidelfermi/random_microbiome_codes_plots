

path<-"/home/bio/Genomics/dada2_github/soukaina_pasteur_salsabil/results_merge" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
ps <- base::readRDS("phyloseq_obj_full_silva_preferd.rds")

sample_data(ps)$Group <- sample_data(ps)$Groups

meta <- data.frame(sample_data(ps))
rank_names(ps)

Top = 30
rank = 6
path = path



ps_rela = phyloseq::transform_sample_counts(ps, function(x) x / sum(x) );ps_rela 
#> phyloseq-class experiment-level object
#> otu_table()   OTU Table:         [ 37178 taxa and 18 samples ]
#> sample_data() Sample Data:       [ 18 samples by 2 sample variables ]
#> tax_table()   Taxonomy Table:    [ 37178 taxa by 7 taxonomic ranks ]
#> phy_tree()    Phylogenetic Tree: [ 37178 tips and 37176 internal nodes ]
#> refseq()      DNAStringSet:      [ 37178 reference sequences ]

ps_P <- ps_rela %>%
  ggClusterNet::tax_glom_wt( rank = rank) 
ps_P
#> phyloseq-class experiment-level object
#> otu_table()   OTU Table:         [ 1074 taxa and 18 samples ]
#> sample_data() Sample Data:       [ 18 samples by 2 sample variables ]
#> tax_table()   Taxonomy Table:    [ 1074 taxa by 7 taxonomic ranks ]

otu_P = as.data.frame((ggClusterNet::vegan_otu(ps_P)))
head(otu_P)

tax_P = as.data.frame(ggClusterNet::vegan_tax(ps_P))

sub_design <- as.data.frame(phyloseq::sample_data(ps_P))
count2 =   otu_P
#数据分组
iris.split <- split(count2,as.factor(sub_design$Group))
#数据分组计算平均值
iris.apply <- lapply(iris.split,function(x)colSums(x[]))
# 组合结果
iris.combine <- do.call(rbind,iris.apply)
ven2 = t(iris.combine)
# head(ven2)
lev = phyloseq::rank.names(ps)[rank]

Taxonomies <- ps %>%
  ggClusterNet::tax_glom_wt(rank = rank) %>% 
  phyloseq::transform_sample_counts(function(x) {x/sum(x)} )%>% 
  phyloseq::psmelt() %>%
  #filter(Abundance > 0.05) %>%
  dplyr::arrange( !!sym(lev))
iris_groups<- dplyr::group_by(Taxonomies, !!sym(lev))
ps0_sum <- dplyr::summarise(iris_groups, mean(Abundance), sd(Abundance))
ps0_sum[is.na(ps0_sum)] <- 0
head(ps0_sum)

colnames(ps0_sum) = c("ID","mean","sd")


ps0_sum <- dplyr::arrange(ps0_sum,desc(mean))
ps0_sum$mean <- ps0_sum$mean *100
ps0_sum <- as.data.frame(ps0_sum)
head(ps0_sum)

top_P = ps0_sum$ID[1:Top];top_P
#>  [1] "Unassigned"                    "Gemmatimonas_aurantiaca"      
#>  [3] "Gaiella_occulta"               "Terrimonas_lutea"             
#>  [5] "Aquicella_siphonis"            "Ralstonia_pickettii"          
#>  [7] "Bacillus_funiculus"            "Pseudolabrys_taiwanensis"     
#>  [9] "Chryseolinea_serpens"          "Pseudoduganella_violaceinigra"

### 开始进一步合并过滤
otu_P = as.data.frame(t(otu_P))
otu_tax = merge(ven2,tax_P,by = "row.names",all = F)
dim(otu_tax)
#> [1] 1074   11
otu_tax[,lev] = as.character(otu_tax[,lev])
otu_tax[,lev][is.na(otu_tax[,lev])] = "others"

i = 1
for (i in 1:nrow(otu_tax)) {
  if(otu_tax[,lev] [i] %in% top_P){otu_tax[,lev] [i] = otu_tax[,lev] [i]}
  
  else if(!otu_tax[,lev] [i] %in% top_P){otu_tax[,lev] [i] = "others"}
  
}

otu_tax[,lev] = as.factor(otu_tax[,lev])
head(otu_tax)

otu_mean = otu_tax[as.character(unique(sub_design$Group))]
head(otu_mean)


row.names(otu_mean) = row.names(otu_tax)
iris.split <- split(otu_mean,as.factor(otu_tax[,lev]))
#数据分组计算平均值
iris.apply <- lapply(iris.split,function(x)colSums(x[]))
# 组合结果
iris.combine <- do.call(rbind,iris.apply)
mer_otu_mean = t(iris.combine)

head(mer_otu_mean )
#>        Aquicella_siphonis Bacillus_funiculus Chryseolinea_serpens
#> Group1         0.04289304         0.02092137           0.02726656
#> Group2         0.03112277         0.06143216           0.02757814
#> Group3         0.03513122         0.01170578           0.02365613
#>        Gaiella_occulta Gemmatimonas_aurantiaca    others
#> Group1      0.07121335               0.1801137 0.6736228
#> Group2      0.11836097               0.1482847 0.9360435
#> Group3      0.06280437               0.1374640 0.7640420
#>        Pseudoduganella_violaceinigra Pseudolabrys_taiwanensis
#> Group1                    0.01523503               0.03331843
#> Group2                    0.02901883               0.02958219
#> Group3                    0.01784443               0.02983005
#>        Ralstonia_pickettii Terrimonas_lutea Unassigned
#> Group1          0.05437782       0.03120037   4.849838
#> Group2          0.03491258       0.03582652   4.547838
#> Group3          0.01315802       0.05091932   4.853445

mi_sam = RColorBrewer::brewer.pal(9,"Set1")
mi_tax = colorRampPalette(RColorBrewer::brewer.pal(9,"Set3"))(length(row.names(mer_otu_mean)))

grid.col = NULL
#这里设置样品颜色
grid.col[as.character(unique(sub_design$Group))] = mi_sam
#设置群落中物种水平颜色
# grid.col[colnames(mer_otu_mean)] = mi_tax
grid.col[row.names(mer_otu_mean)] = mi_tax

FileName2 <- paste(path,"/",phyloseq::rank.names(ps)[rank],"_cricle",".pdf", sep = "")
pdf(FileName2, width = 12, height = 8)

#gap.degree修改间隔，不同小块之间的间隔
circlize::circos.par(gap.degree = c(rep(2, nrow(mer_otu_mean)-1), 10, rep(2, ncol(mer_otu_mean)-1), 10),
                     start.degree = 180)
circlize::chordDiagram(mer_otu_mean,
                       directional = F,
                       diffHeight = 0.06,
                       grid.col = grid.col, 
                       reduce = 0,
                       transparency = 0.5, 
                       annotationTrack =c("grid", "axis"),
                       preAllocateTracks = 2
)

circlize::circos.track(track.index = 1, panel.fun = function(x, y) {
  circlize::circos.text(circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1], circlize::CELL_META$sector.index,
                        facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))}, bg.border = NA)# here set bg.border to NA is important
circlize::circos.clear()
dev.off()
#> png 
#>   2

grid.col = NULL
#这里设置样品颜色
grid.col[as.character(unique(sub_design$Group))] = mi_sam
#设置群落中物种水平颜色
# grid.col[colnames(mer_otu_mean)] = mi_tax
grid.col[row.names(mer_otu_mean)] = mi_tax
FileName2 <- paste(path,"/",phyloseq::rank.names(ps)[rank],"_cricle",".png", sep = "")
png(FileName2, res=300, width = 3800, height = 3308)

#gap.degree修改间隔，不同小块之间的间隔
circlize::circos.par(gap.degree = c(rep(2, nrow(mer_otu_mean)-1), 10, rep(2, ncol(mer_otu_mean)-1), 10),
                     start.degree = 180)
circlize::chordDiagram(mer_otu_mean,directional = F,
                       reduce = 0,
                       diffHeight = 0.06,grid.col = grid.col, transparency = 0.5, annotationTrack =c("grid", "axis"),
                       preAllocateTracks = 2
)

circlize::circos.track(track.index = 2, panel.fun = function(x, y) {
  circlize::circos.text(circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1]+0.2, circlize::CELL_META$sector.index,
                        facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))}, bg.border = NA) # here set bg.border to NA is important
circlize::circos.clear()
dev.off()
#> png 
#>   2
FileName2 <- paste(path, "/", phyloseq::rank.names(ps)[rank], "_cricle", ".svg", sep = "")
svg(FileName2, width = 12, height = 8)

circlize::circos.par(
  gap.degree = c(rep(2, nrow(mer_otu_mean) - 1), 10, rep(2, ncol(mer_otu_mean) - 1), 10),
  start.degree = 180
)

circlize::chordDiagram(
  mer_otu_mean,
  directional = FALSE,
  diffHeight = 0.06,
  grid.col = grid.col,
  reduce = 0,
  transparency = 0.5,
  annotationTrack = c("grid", "axis"),
  preAllocateTracks = 2
)

circlize::circos.track(track.index = 1, panel.fun = function(x, y) {
  circlize::circos.text(
    circlize::CELL_META$xcenter,
    circlize::CELL_META$ylim[1],
    circlize::CELL_META$sector.index,
    facing = "clockwise",
    niceFacing = TRUE,
    adj = c(0, 0.5)
  )
}, bg.border = NA)

circlize::circos.clear()
dev.off()

