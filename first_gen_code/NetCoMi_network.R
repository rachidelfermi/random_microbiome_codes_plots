library(SpiecEasi)
library(igraph)
library(NetCoMi)
library(phyloseq)
# import data
getwd()

path<-"/home/bio/Genomics/dada2_github/soukaina_pasteur_salsabil/results_merge" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
ps <- base::readRDS("phyloseq_obj_full_silva_preferd.rds")
sample_data(ps)$Groups <- trimws(sample_data(ps)$Groups)
gut = subset_samples(ps, Groups == "Alzheimer") # 장 마이크로바이옴 샘플만 추출
sample_data(gut)

# 2. processing data
myTaxa100 = names(sort(taxa_sums(gut), decreasing = TRUE)[1:100]) # Top 100 taxa만 추출
gut.1 = prune_taxa(myTaxa100, gut)
rank_names(gut.1)
# 3. filtering
rank_names(gut.1)
gut_genus <- tax_glom(gut.1, taxrank = "Species") # Agglomerate to genus level

taxtab <- as(phyloseq::tax_table(gut_genus), "matrix")


# 4. 이름 수정 
gut_genus_renamed <- NetCoMi::renameTaxa(gut_genus,
                                         pat = "<name>",
                                         substPat = "<name>_<subst_name>(<subst_R>)",
                                         numDupli = "Species")


# 4. 네크워크 구성 
# Network construction and analysis
net_genus <- netConstruct(gut_genus_renamed,       # phyloseq
                          taxRank = "Species",       # 기준 tax level
                          measure = "spearman",    # spearman correlation 으로 계산해보자
                          zeroMethod = "multRepl",
                          normMethod = "clr",      # transformation
                          sparsMethod = "threshold",
                          thresh = 0.3,
                          verbose = 3)

props_genus <- netAnalyze(net_genus, clustMethod = "cluster_fast_greedy")

plotHeat(mat = props_genus$graphletLCC$gcm1,
         pmat = props_genus$graphletLCC$pAdjust1,
         type = "mixed",
         title = "GCM", 
         colorLim = c(-1, 1),
         mar = c(2, 0, 2, 0))

# 5. plot layout 설정하기
graph3 <- igraph::graph_from_adjacency_matrix(net_genus$adjaMat1, 
                                              weighted = TRUE)
set.seed(42) # 모양 고정
lay_fr <- igraph::layout_with_fr(graph3)

rownames(lay_fr) <- rownames(net_genus$adjaMat1) # Row names of the layout matrix must match the node names

phylcol <- c(
  "cyan", "blue3", "red", "lawngreen", "yellow", "deeppink",
  "darkorange", "purple", "darkturquoise", "gold",
  "magenta", "dodgerblue", "mediumvioletred", "tomato",
  "coral", "plum", "darkolivegreen3", "navy", "hotpink",
  "mediumseagreen", "indianred1", "steelblue", "turquoise", "olivedrab"
)

phylcol_transp <- colToTransp(phylcol, 60)
plot_netcomi_core <- function(props_genus, lay_fr, phylcol, physeq_obj, phylcol_transp) {
  # 1. Set margins for space
  par(mar = c(1, 1, 1, 1))
  
  # 2. Draw network
  plot(props_genus,
       layout = lay_fr,
       labelLength = 10,
       cexNodes = 0.8,
       cexHubs = 1.1,
       colorVec = phylcol,
       posCol = "darkturquoise",
       negCol = "orange",
       cexLabels = 2,
       title1 = " ",
       showTitle = TRUE,
       cexTitle = 2.3)
  
  # 3. Prepare phylum labels
  taxtab <- as(phyloseq::tax_table(physeq_obj), "matrix")
  phyla <- as.factor(gsub("p__", "", taxtab[, "Phylum"]))
  names(phyla) <- taxtab[, "Phylum"]
  legend_labels <- c("Phylum:", levels(phyla))
  
  # 4. Add phylum color legend
  legend(x = -1.2, y = 1.1,
         cex = 1, pt.cex = 1.5,
         legend = legend_labels,
         col = c("white", phylcol_transp),
         bty = "n",
         pch = c(NA, rep(16, length(phyla))),
         x.intersp = 0.6, y.intersp = 0.6)
  
  # 5. Add correlation color legend
  legend(0.5, 1.1, cex = 1, title = "Estimated correlation:",
         legend = c(expression(bold("+")), expression(bold("-"))),
         lty = 1, lwd = 3, col = c("darkturquoise", "orange"),
         bty = "n", horiz = TRUE)
}

# Save as PNG
png("netComi_SP_network_AD_Spearman.png", width = 2000, height = 1800, res = 300)
plot_netcomi_core(props_genus, lay_fr, phylcol, physeq_obj = gut_genus_renamed, phylcol_transp)
dev.off()

# Save as SVG
svg("netComi_SP_network_AD_Spearman.svg", width = 8, height = 7.2)
plot_netcomi_core(props_genus, lay_fr, phylcol, physeq_obj = gut_genus_renamed, phylcol_transp)
dev.off()


