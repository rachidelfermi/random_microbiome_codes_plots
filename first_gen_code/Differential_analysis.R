library(ggplot2)
library(edgeR)
library(DESeq2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)


# Set paths
path <- "/home/bio/Genomics/dada2_github/bulbul/results/new_its"
setwd(path)
alppath <- file.path(path, "result_and_plot")
fs::dir_create(alppath)
physeq_obj = base::readRDS("physeq_obj_ITS.rds")
# Define and create directories for storing differential abundance results
diffpath = paste(alppath,"/diff_tax/",sep = "")
dir.create(diffpath)

diffpath.1 = paste(diffpath,"DEsep2/",sep = "")
dir.create(diffpath.1)

diffpath.2 = diffpath.1


#adapt metadata to the script
sample_data(ps)$Group <- sample_data(ps)$Type
# Script parameters
group  = "Group"
pvalue = 0.05
lfc = 0
artGroup = NULL
method = "TMM"
j = 2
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

# Extract sample metadata
phyloseq::sample_data(ps)$Group <- make.names(phyloseq::sample_data(ps)$Group)  # Convert invalid names to valid R syntax
phyloseq::sample_data(ps)$Group <- gsub(" ", "_", phyloseq::sample_data(ps)$Group)  # Replace spaces with underscores
sub_design <- as.data.frame(phyloseq::sample_data(ps))

# Extract unique group levels
Desep_group <- as.character(levels(as.factor(sub_design$Group)))

if (is.null(artGroup)) {
  # Create pairwise group comparisons
  aaa = combn(Desep_group, 2)
} else {
  aaa  = as.matrix(b)
}

# Extract OTU table
otu_table = as.data.frame(ggClusterNet::vegan_otu(ps))
count = as.matrix(otu_table)
count <- t(count)

# Ensure the design matrix aligns with sample groups
sub_design <- as.data.frame(phyloseq::sample_data(ps))
sub_design$SampleType = as.character(sub_design$Group)
sub_design$SampleType <- as.factor(sub_design$Group)


# Create DGE list for differential abundance analysis
d = edgeR::DGEList(counts = count, group = sub_design$SampleType)
d = edgeR::calcNormFactors(d, method = method)  # Normalize using TMM method

# Construct experimental design matrix
design.mat = model.matrix(~ 0 + d$samples$group)
colnames(design.mat) = levels(sub_design$SampleType)

# Estimate dispersion and fit the GLM model
d2 = edgeR::estimateGLMCommonDisp(d, design.mat)
d2 = edgeR::estimateGLMTagwiseDisp(d2, design.mat)
fit = edgeR::glmFit(d2, design.mat)

# Differential abundance analysis for each group comparison
for (i in 1:dim(aaa)[2]) {
  Desep_group = aaa[,i]
  print(Desep_group)
  
  # Define contrast for comparison
  group = paste(Desep_group[1], Desep_group[2], sep = "-")
  BvsA <- limma::makeContrasts(contrasts = group, levels = c(as.character(levels(as.factor(sub_design$Group)))))
  
  # Perform differential abundance testing
  lrt = edgeR::glmLRT(fit, contrast = BvsA)
  de_lrt = edgeR::decideTestsDGE(lrt, adjust.method = "fdr", p.value = pvalue, lfc = lfc)
  
  # Store results
  x = lrt$table
  x$sig = de_lrt
  x <- cbind(x, padj = p.adjust(x$PValue, method = "fdr"))
  
  enriched = row.names(subset(x, sig == 1))
  depleted = row.names(subset(x, sig == -1))
  
  # Classify differential results
  x$level = as.factor(ifelse(as.vector(x$sig) == 1, "enriched", ifelse(as.vector(x$sig) == -1, "depleted", "nosig")))
  x = data.frame(row.names = row.names(x), logFC = x$logFC, level = x$level, p = x$PValue)
  
  # Filter for significant taxa
  x1 = x %>%
    dplyr::filter(level %in% c("enriched", "depleted", "nosig"))
  
  x1$Genus = row.names(x1)
  
  x2 <- x1 %>%
    dplyr::mutate(ord = logFC^2) %>%
    dplyr::filter(level != "nosig") %>%
    dplyr::arrange(desc(ord)) %>%
    head(n = 5)
  
  # Save top 5 differentially abundant taxa
  file = paste(path, "/", group, j, "_", "Edger_Volcano_Top5.csv", sep = "")
  write.csv(x2, file, quote = F)
  
  # Generate volcano plot
  p <- ggplot(x1, aes(x = logFC, y = -log2(p), colour = level)) +
    geom_point() +
    geom_hline(yintercept = -log10(0.2), linetype = 4, color = 'black', size = 0.5) +
    geom_vline(xintercept = c(-1,1), linetype = 3, color = 'black', size = 0.5) +
    ggrepel::geom_text_repel(data = x2, aes(x = logFC, y = -log2(p), label = Genus), size = 1) +
    scale_color_manual(values = c('blue2', 'red2', 'gray30')) + 
    ggtitle(group) + theme_bw()
  
  # Save volcano plot
  file = paste(path, "/", group, j, "_", "Edger_Volcano.pdf", sep = "")
  ggsave(file, p, width = 8, height = 6)
  
  file = paste(path, "/", group, j, "_", "Edger_Volcano.png", sep = "")
  ggsave(file, p, width = 8, height = 6)
  
  colnames(x) = paste(group, colnames(x), sep = "")
  
  if (i == 1) {
    table = x
  } else {
    table = cbind(table, x)
  }
}

# Normalize abundance table
count = as.matrix(count)
norm = t(t(count) / colSums(count))
norm1 = norm %>%
  t() %>%
  as.data.frame()

# Calculate mean abundance per group
iris.split <- split(norm1, as.factor(sub_design$SampleType))
iris.apply <- lapply(iris.split, function(x) colMeans(x))
iris.combine <- do.call(rbind, iris.apply)
norm2 = t(iris.combine)

norm2 = as.data.frame(norm2)

x = cbind(table, norm2)

# Append taxonomy data if available
if (!is.null(ps@tax_table)) {
  taxonomy = as.data.frame(ggClusterNet::vegan_tax(ps))
  taxonomy$id = rownames(taxonomy)
  tax = taxonomy[row.names(x),]
  x = x[rownames(tax), ]
  
  if (length(colnames(taxonomy)) == 7) {
    x$phylum = tax$phylum
    x$class = tax$class
    x$order = tax$order
    x$family = tax$family
    x$genus = tax$genus
  } else if (length(colnames(taxonomy)) == 8) {
    x$phylum = tax$phylum
    x$class = tax$class
    x$order = tax$order
    x$family = tax$family
    x$genus = tax$genus
    x$species = tax$species
  } else if (length(colnames(taxonomy)) == 9) {
    x$phylum = tax$phylum
    x$class = tax$class
    x$order = tax$order
    x$family = tax$family
    x$genus = tax$genus
    x$species = tax$species
  }
}

# Save final results
res = x
filename = paste(diffpath.2, "/", "_", j, "_", "edger_all.csv", sep = "")
write.csv(res, filename, quote = F)


###################################################################################
j = "Phylum"   # Taxonomic level to analyze
group  = "Group"   # Metadata group column
pvalue = 0.05   # Significance threshold
artGroup = NULL   # Custom group comparison (if any)
path = diffpath   # Output directory for results

if (j %in% c("OTU","gene","meta")) {
  ps = ps  # Keep as is
} else if (j %in% c(1:7)) {
  ps = ps %>% ggClusterNet::tax_glom_wt(ranks = j)  # Aggregate OTUs
} else if (j %in% c("Kingdom","Phylum","Class","Order","Family","Genus","Species")) {
  # Do nothing
} else {
  ps = ps
  print("unknown j, checked please")
}

# Extract Unique Sample Groups
Desep_group <- ps %>% 
  phyloseq::sample_data() %>%
  .$Group %>%
  as.factor() %>%
  levels() %>%
  as.character()


if ( is.null(artGroup)) {
  aaa = combn(Desep_group,2)  # Generate all possible group comparisons
} else {
  aaa  = as.matrix(b)  # Use predefined group comparisons
}
#Extract and Prepare OTU Table
count <-  ps %>% 
  ggClusterNet::vegan_otu() %>% round(0) %>%
  t()
#Extract Metadata Table
map = ps %>% 
  phyloseq::sample_data() %>%
  as.tibble() %>%
  as.data.frame()

#Create DESeq2 Dataset and Normalize
dds <- DESeq2::DESeqDataSetFromMatrix(countData = count,
                                      colData = map,
                                      design = ~ Group)


 # Keep taxa with at least 10 total counts
dds <- estimateSizeFactors(dds, type = "poscounts")
dds2 <- DESeq2::DESeq(dds)

# Perform differential abundance analysis for each pairwise comparison
table_list <- list()  # Initialize a list to store results

for (i in 1:dim(aaa)[2]) {
  Desep_group <- aaa[, i]
  print(Desep_group)
  
  group <- paste(Desep_group[1], Desep_group[2], sep = "-")
  
  # Extract results using DESeq2
  res <- DESeq2::results(dds2, contrast = c("Group", Desep_group), alpha = 0.05)
  
  # Process results
  x <- data.frame(row.names = row.names(res), 
                  logFC = res$log2FoldChange, 
                  level = as.factor(ifelse(res$padj < 0.05 & res$log2FoldChange > 0, "enriched",
                                           ifelse(res$padj < 0.05 & res$log2FoldChange < 0, "depleted", "nosig"))),
                  p = res$pvalue)
  
  # Filter significant taxa
  x1 <- dplyr::filter(x, level %in% c("enriched", "depleted", "nosig"))
  x1$Genus <- row.names(x1)
  
  # Select top 5 most significant taxa
  x2 <- x1 %>% dplyr::mutate(ord = logFC^2) %>%
    dplyr::filter(level != "nosig") %>%
    dplyr::arrange(desc(ord)) %>%
    head(n = 5)
  
  # Save top 5 results
  write.csv(x2, file = paste(path, "/", group, j, "_", "DESep2_Volcano_Top5.csv", sep = ""), quote = FALSE)
  
  # Generate volcano plot
  p <- ggplot(x1, aes(x = logFC, y = -log2(p), colour = level)) +
    geom_point() +
    geom_hline(yintercept = -log10(0.2), linetype = 4, color = 'black', size = 0.5) +
    geom_vline(xintercept = c(-1, 1), linetype = 3, color = 'black', size = 0.5) +
    ggrepel::geom_text_repel(data = x2, aes(x = logFC, y = -log2(p), label = Genus), size = 1) +
    scale_color_manual(values = c('blue2', 'red2', 'gray30')) + 
    ggtitle(group) + theme_bw()
  
  # Save volcano plots
  ggsave(paste(path, "/", group, j, "_", "DESep2_Volcano.pdf", sep = ""), p, width = 8, height = 6)
  ggsave(paste(path, "/", group, j, "_", "DESep2_Volcano.png", sep = ""), p, width = 8, height = 6)
  
  colnames(x) <- paste(group, colnames(x), sep = "")
  
  # Store results
  table_list[[i]] <- x
}

# Combine results
table <- do.call(cbind, table_list)

# Normalize abundance data
norm <- t(t(as.matrix(count)) / colSums(count))  # Normalize to total 100
norm1 <- as.data.frame(t(norm))  # Transpose and convert to data frame
head(norm1)





