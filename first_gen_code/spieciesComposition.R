

path<-"/home/bio/Genomics/dada2_github/soukaina_pasteur_salsabil/results_merge" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
ps <- base::readRDS("phyloseq_obj_full_silva_preferd.rds")

library(ggtree)
alppath <- file.path(path, "result_and_plot/")
fs::dir_create(alppath)
barpath = paste(alppath,paste0("circle_Micro_strack_bar/"),sep = "")

dir.create(barpath)
barplot_colors <- c(
  "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
  "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
  "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5",
  "#c49c94", "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5",
  "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173",
  "#5254a3", "#8ca252", "#bd9e39", "#ad494a", "#a55194"
)


sample_data(ps)
ps <- prune_samples(sample_sums(ps) > 1000, ps)
Top = 20
dist = "bray"
cuttree = 3
Group="Groups"
hcluter_method = "complete"
gnum = phyloseq::sample_data(ps)[[Group]] %>% unique() %>% length()
gnum

# Standardize phyloseq(ps) object
otu = ps %>% 
  ggClusterNet::scale_micro() %>%
  ggClusterNet::vegan_otu() %>% t() %>%
  as.data.frame()
# Export OTU table
# otu = as.data.frame(t(vegan_otu(ps1_rela)))

# Compute distance matrix
unif = phyloseq::distance(ps %>% ggClusterNet::scale_micro(), method = dist)

# Hierarchical clustering, method defaults to "complete"
hc <- stats::hclust(unif, method = hcluter_method)

# Group samples based on hierarchical clustering
clus <- cutree(hc, cuttree)

d = data.frame(label = names(clus), 
               member = factor(clus))

# Extract mapping file
map = as.data.frame(phyloseq::sample_data(ps))

dd = merge(d, map, by = "row.names", all = F)
row.names(dd) = dd$Row.names 
dd$Row.names = NULL

# ggtree visualization
p  = ggtree::ggtree(hc, layout='circular') %<+% dd + 
  geom_tippoint(size=5, shape=21, aes(fill= !!sym(Group), x=x)) + 
  geom_tiplab(aes(color = !!sym(Group), x=x * 1.4), hjust=1, offset=0.5, show.legend = FALSE) + xlim(-0.5, NA)
p

# Merge data at the Phylum level
psdata = ggClusterNet::tax_glom_wt(ps = ps %>% ggClusterNet::scale_micro(), ranks = "Genus")

# Convert abundance values to relative abundance
psdata = psdata %>% phyloseq::transform_sample_counts(function(x) {x / sum(x)} )

# Extract OTU and taxonomy annotation tables
otu = phyloseq::otu_table(psdata)
tax = phyloseq::tax_table(psdata)
head(tax)

# Filter and merge based on the specified Top number
j = "Genus"
for (i in 1:dim(tax)[1]) {
  if (row.names(tax)[i] %in% names(sort(rowSums(otu), decreasing = TRUE)[1:Top])) {
    tax[i, j] = tax[i, j]
  } else {
    tax[i, j] = "Other"
  }
}
phyloseq::tax_table(psdata) = tax

# Convert to a data frame
Taxonomies <- psdata %>% phyloseq::psmelt()

Taxonomies$Abundance = Taxonomies$Abundance * 100
Taxonomies$OTU = NULL
colnames(Taxonomies)[1] = "id"

head(Taxonomies)

dat2 = data.frame(id = Taxonomies$id, Abundance = Taxonomies$Abundance, Genus = Taxonomies$Genus)
head(dat2)

# Add abundance bar plot to circular tree

p2 <-  p  + 
  ggnewscale::new_scale_fill() + 
  ggtreeExtra::geom_fruit(
    data = dat2,
    geom = geom_bar,
    mapping = aes(
      x = Abundance, 
      y = id, 
      fill = Genus
    ),
    stat = "identity",
    width = 0.4,
    orientation = "y",
    offset = 1.2,
    pwidth = 2.4,
    axis.params = list(
      axis = "x", 
      text.angle = -40, 
      hjust = 0, 
      vjust = 0.5, 
      nbreak = 4
    )
  ) +
  scale_fill_manual(
    values =  c(barplot_colors),
    guide = guide_legend(keywidth = 0.5, keyheight = 0.5, order = 5)
  ) + theme_void()

p2

# Save plot as JPG
FileName2 <- paste(barpath, "/a2_", "_bar", ".jpg", sep = "")
ggsave(FileName2, p2, width = 10, height = 8)

# Save plot as PDF
FileName2 <- paste(barpath, "/a2_", "_bar", ".pdf", sep = "")
ggsave(FileName2, p2, width = 10, height = 8)

# Merge distance and abundance calculations
dist = "bray"
j = "Genus" # Plot an abundance chart at the Phylum level
# rep = 6 # Number of replicates is 6
Top = 20 # Extract the top 10 most abundant species for annotation
tran = TRUE # Convert to relative abundance values
hcluter_method = "complete"
Group = "Groups"
cuttree = 2

# Standardize phyloseq(ps) object
ps1_rela = phyloseq::transform_sample_counts(ps, function(x) x / sum(x) )

# Export OTU table
otu = as.data.frame(t(ggClusterNet::vegan_otu(ps1_rela)))

# Compute distance matrix
unif = phyloseq::distance(ps1_rela, method = dist)

# Hierarchical clustering, method defaults to "complete"
hc <- stats::hclust(unif, method = hcluter_method)

# Group samples based on hierarchical clustering
clus <- stats::cutree(hc, cuttree)

# Extract group labels from the tree
d = data.frame(label = names(clus), 
               member = factor(clus))

# Extract mapping file
map = as.data.frame(phyloseq::sample_data(ps))

# Merge tree information into sample metadata
dd = merge(d, map, by = "row.names", all = F)
row.names(dd) = dd$Row.names 
dd$Row.names = NULL

# library(tidyverse)
# ggtree绘图 #----
p  = ggtree::ggtree(hc) %<+% dd + 
  geom_tippoint(size=5, shape=21, aes(fill= !!sym(Group), x=x)) + 
  geom_tiplab(aes(color = !!sym(Group),x=x * 1.2), hjust=1, show.legend = FALSE)
p

# Merge data at the specified taxonomic rank (j)
psdata = ggClusterNet::tax_glom_wt(ps = ps1_rela, ranks = j)

# Convert abundance values
if (tran == TRUE) {
  psdata = psdata %>% phyloseq::transform_sample_counts(function(x) {x / sum(x)} )
}

# Extract OTU and taxonomy annotation tables
otu = phyloseq::otu_table(psdata)
tax = phyloseq::tax_table(psdata)

# Filter and merge based on the specified Top number
for (i in 1:dim(tax)[1]) {
  if (row.names(tax)[i] %in% names(sort(rowSums(otu), decreasing = TRUE)[1:Top])) {
    tax[i, j] = tax[i, j]
  } else {
    tax[i, j] = "Other"
  }
}
phyloseq::tax_table(psdata) = tax

# Convert to a data frame
Taxonomies <- psdata %>% 
  phyloseq::psmelt()
head(Taxonomies)

Taxonomies$Abundance = Taxonomies$Abundance * 100

Taxonomies$OTU = NULL
colnames(Taxonomies)[1] = "id"

head(Taxonomies)


p <- p + ggnewscale::new_scale_fill()
p

p1 <- facet_plot(p, panel = 'Stacked Barplot', data = Taxonomies, geom = ggstance::geom_barh,mapping = aes(x = Abundance, fill = !!sym(j)),color = "black",stat='identity' )   
p1

grotax <- Taxonomies %>%
  dplyr::group_by(!!sym(Group),!!sym(j)) %>%
  dplyr::summarise(Abundance = sum(Abundance))
head(grotax)

data = c()
i = 2
for (i in 1:length(unique(phyloseq::sample_data(psdata)[[Group]]))) {  # Use [[Group]] to reference column dynamically
  a <- as.data.frame(table(phyloseq::sample_data(psdata)[[Group]]))[i,1]
  
  b <- as.data.frame(table(phyloseq::sample_data(psdata)[[Group]]))[i,2]
  
  c <- grotax %>% 
    dplyr::filter(!!sym(Group) == a)  # Use !!sym(Group) to filter dynamically
  
  c$Abundance <- c$Abundance / b
  head(c)
  
  data = c  # Store filtered data
  
  if (i == 1) {
    table = data
  } else {
    table = rbind(table, data)
  }
}

sum(grotax$Abundance)
head(table)


#-- Plot the clustering results based on grouping
ps1_rela = phyloseq::transform_sample_counts(ps, function(x) x / sum(x) )

# Merge OTU table based on groups
otu = as.data.frame((ggClusterNet::vegan_otu(ps1_rela)))

# Split OTU table by group
iris.split <- split(otu, as.factor(phyloseq::sample_data(ps1_rela)[[Group]]))

# Compute column means for each group
iris.apply <- lapply(iris.split, function(x) colMeans(x))

# Combine the results
iris.combine <- do.call(rbind, iris.apply)
otuG = t(iris.combine)

# Create a new phyloseq object using the grouped OTU table
ps = phyloseq::phyloseq(
  phyloseq::otu_table(otuG, taxa_are_rows = TRUE),
  phyloseq::tax_table(ps1_rela)
)

# Perform hierarchical clustering
hc = ps %>%
  phyloseq::distance(method = dist) %>%
  stats::hclust(method = hcluter_method)

# Group samples based on hierarchical clustering
clus <- cutree(hc, cuttree)

# Extract cluster labels and group numbers from the tree
d = data.frame(label = names(clus), 
               member = factor(clus))

# Extract the mapping file
map = data.frame(
  ID = unique(phyloseq::sample_data(ps1_rela)[[Group]]),
  row.names = unique(phyloseq::sample_data(ps1_rela)[[Group]]),
  Group = unique(phyloseq::sample_data(ps1_rela)[[Group]])
)

# Merge clustering information with sample metadata
dd = merge(d, map, by = "row.names", all = FALSE)
row.names(dd) = dd$Row.names
dd$Row.names = NULL

# ggtree visualization #----
p3  = ggtree(hc) %<+% dd + 
  geom_tippoint(size=1, shape=21, aes(fill= member, x=x)) + 
  geom_tiplab(aes(color = member, x=x * 1.2), hjust=1)
p3

p3 <- p3 + ggnewscale::new_scale_fill()
head(grotax)
p4 <- facet_plot(p3, panel = 'Stacked Barplot', data = table, geom = ggstance::geom_barh,mapping = aes(x = Abundance, fill = !!sym(j)),color = "black",stat='identity' )   
p4
# return(list(p,p1,p3,p4,Taxonomies))

p5_1 <- p
p5_2 <- p1
p5_3 <- p3
p5_4 <- p4
clubardata <- Taxonomies

FileName1 <- paste(barpath,"/a2_",j,"_cluster_sample",".pdf", sep = "")
ggsave(FileName1, p5_1, width = 10, height = 8 ,limitsize = FALSE)
FileName1 <- paste(barpath,"/a2_",j,"_cluster_bar_sample",".pdf", sep = "")
ggsave(FileName1, p5_2, width = 10, height = 8 ,limitsize = FALSE)
FileName1 <- paste(barpath,"/a2_",j,"_cluster_sample",".jpg", sep = "")
ggsave(FileName1, p5_1, width = 6, width = 10, height = 8 ,limitsize = FALSE)
FileName1 <- paste(barpath,"/a2_",j,"_cluster_bar_sample",".jpg", sep = "")
ggsave(FileName1, p5_2,  width = 14, height = 8 ,limitsize = FALSE)

FileName1 <- paste(barpath,"/a2_",j,"_cluster_Group",".pdf", sep = "")
ggsave(FileName1, p5_3, width = 6, height = 10,limitsize = FALSE)
FileName1 <- paste(barpath,"/a2_",j,"_cluster_bar_Group",".pdf", sep = "")
ggsave(FileName1, p5_4, width = 12, height = 10 ,limitsize = FALSE)
FileName1 <- paste(barpath,"/a2_",j,"_cluster_Group",".jpg", sep = "")
ggsave(FileName1, p5_3, width = 6, height = 10 ,limitsize = FALSE)
FileName1 <- paste(barpath,"/a2_",j,"_cluster_bar_Group",".jpg", sep = "")
ggsave(FileName1, p5_4, width = 12, height = 10 ,limitsize = FALSE)

FileName <- paste(barpath,"/a2_",j,"_cluster_bar_data",".csv", sep = "")
write.csv(clubardata,FileName)
