library(SpiecEasi)
library(igraph)
library(NetCoMi)
library(phyloseq)
# import data
getwd()
ps <- base::readRDS("results/physeq_obj_800_rarefy.rds")
sample_data(ps)$Category <- trimws(sample_data(ps)$Category)
unique(sample_data(ps)$Category)
gut = subset_samples(ps, Category %in% c("CC after treatment")) # 장 마이크로바이옴 샘플만 추출
group <-"CC after treatment"

# 2. processing data
myTaxa100 = names(sort(taxa_sums(gut), decreasing = TRUE)[1:200]) # Top 100 taxa만 추출
gut.1 = prune_taxa(myTaxa100, gut)

# 3. filtering
gut_genus <- tax_glom(gut.1, taxrank = "Family") # Agglomerate to genus level

taxtab <- as(phyloseq::tax_table(gut_genus), "matrix")


# 4. 이름 수정 
gut_genus_renamed <- NetCoMi::renameTaxa(gut_genus,
                                         pat = "<name>",
                                         substPat = "<name>_<subst_name>(<subst_R>)",
                                         numDupli = "Family")


# 4. 네크워크 구성 
# Network construction and analysis
net_genus <- netConstruct(gut_genus_renamed,       # phyloseq
                          taxRank = "Family",       # 기준 tax level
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


graph3 <- igraph::graph_from_adjacency_matrix(net_genus$adjaMat1, 
                                              weighted = TRUE)
set.seed(42) # 모양 고정
lay_fr <- igraph::layout_with_fr(graph3)

rownames(lay_fr) <- rownames(net_genus$adjaMat1) # Row names of the layout matrix must match the node names


jpeg(paste0("network_main_", group, "_spearman.jpg"), width = 2500, height = 1800, res = 300)
plot(props_genus,
     layout = lay_fr,
     labelLength = 10,
     cexNodes = 0.8,
     cexHubs = 1.1,
     colorVec = phylcol,
     posCol = "darkturquoise",
     negCol = "orange",
     cexLabels = 2,
     fontLabels = 5,
     title1 = "",
     showTitle = TRUE,
     cexTitle = 2.3)
dev.off()


# ----- 2. Save phylum legend -----
jpeg(paste0("network_legend_phylum_", group, "_spearman.jpg"), width = 1200, height = 1000, res = 300)
par(mar = c(2, 2, 2, 2))  # Reduce margins if needed
plot.new()
legend("center",
       cex = 1.5, pt.cex = 2,
       title = expression(bold("Phylum:")),
       legend = levels(phyla),
       col = phylcol_transp,
       bty = "n", pch = 16,
       x.intersp = 0.6, y.intersp = 0.9)
dev.off()

# ----- 3. Save correlation legend -----
jpeg(paste0("network_legend_corr_", group, "_spearman.jpg"), width = 1000, height = 600, res = 300)
par(mar = c(2, 2, 2, 2))
plot.new()
legend("center",
       cex = 1.5,
       title = expression(bold(" Estimated correlation:")),
       legend = c(expression(bold("+")), expression(bold("-"))),
       lty = 1, lwd = 5,
       col = c("darkturquoise", "orange"),
       bty = "n", horiz = TRUE)
dev.off()








# # Save the plot as a JPG file
# jpeg(paste0("network_family_", group, "_spearman.jpg"),width = 2500, height = 1800, res = 300)
# plot(props_genus,              # Network components
#      layout = lay_fr,          # Layout of the network plot (e.g., "spring" is also possible)
#      labelLength = 10,         # Length of node labels
#      cexNodes = 0.8,           # Size of the nodes
#      cexHubs = 1.1,            # Size of central (hub) nodes
#      colorVec = phylcol,       # Colors for edges (based on phylum)
#      posCol = "darkturquoise", # Color for positive correlation edges
#      negCol = "orange",        # Color for negative correlation edges
#      cexLabels = 2,            # Font size of node labels
#      fontLabels = 5,  
#      title1 = "",  # Plot title
#      showTitle = TRUE,         # Show the title
#      cexTitle = 2.3)           # Font size of the title
# # Get phyla names
# taxtab <- as(phyloseq::tax_table(gut_genus_renamed), "matrix")
# phyla <- as.factor(gsub("p__", "", taxtab[, "Phylum"]))
# names(phyla) <- taxtab[, "Phylum"]
# # index color 
# phylcol <- c("cyan", "blue3", "red", "lawngreen", "yellow", "deeppink")
# phylcol_transp <- colToTransp(phylcol, 60)
# # Phylum color index
#  legend(-1, 1, cex = 1, pt.cex = 2, title = expression(bold("Phylum:")), 
#        legend=levels(phyla), col = phylcol_transp, bty = "n", pch = 16 , x.intersp = 0.3,y.intersp = 0.5,title.adj = 0.2,        
#         text.width = max(strwidth(levels(phyla))) * 1.1) 
# # correlation color index
# legend(-1, 0.4, cex = 1, title =expression(bold("estimated correlation:")) ,
#        legend = c(expression(bold("+")),expression(bold("-"))), lty = 1, lwd = 5, col = c("darkturquoise","orange"), 
#        bty = "n", horiz = TRUE)
# # Close the graphics device and save the file
# dev.off()

