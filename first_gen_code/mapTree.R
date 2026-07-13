library(phangorn)
library(ape)
library(ggplot2)
library(tidyverse)
library(reshape2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)
library(ggtree)
rm(list=ls())
path<-"/home/bio/Genomics/dada2_github/malika/malika_16s/16s_vaginal_microbiota_malika/results" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files(path)
getwd()

# Load ASVs fasta

# Load OTU table, taxonomy, and metadata
otu_table <- read.table("ASVs_counts.tsv", header=TRUE, row.names=1, sep="\t")
taxonomy <- read.table("ASVs_taxonomy.tsv", header=TRUE, row.names=1, sep="\t")
metadata <- read.csv("Metadata_vaginal_microbiota.csv", row.names=1, sep="\t")
# Get the number of unique taxa
num_taxa <- nrow(taxonomy)  # Number of ASVs or taxa

# Generate a random tree with the same number of taxa
random_tree <- rtree(num_taxa, rooted=TRUE)

# Assign taxonomy-based tip labels
random_tree$tip.label <- rownames(taxonomy)
# Convert to Phyloseq format
otu <- otu_table(otu_table, taxa_are_rows=TRUE)
tax <- tax_table(as.matrix(taxonomy))
meta <- sample_data(metadata)



# Create phyloseq object
physeq <- phyloseq(otu, tax, meta, random_tree)

# Save for future use
saveRDS(physeq, file="phyloseq_object.rds")
save(physeq, file="phyloseq.Rdata")

tree <- phy_tree(physeq)
otu_df <- as.data.frame(otu_table(physeq))
tax_table_df <- as.data.frame(tax_table(physeq))

# Ensure rownames of otu_table match tip labels
otu_df$Taxon <- rownames(otu_df)

# Convert to long format (for abundance mapping)
otu_long <- pivot_longer(otu_df, cols = -Taxon, names_to = "Sample", values_to = "Abundance")

# Convert tree to ggtree format
p <- ggtree(tree, layout="circular") +
  theme_minimal() +
  labs(title="Microbiome Maptree")

# Ensure only taxa present in the tree are included
otu_long <- otu_long %>% 
  filter(Taxon %in% tree$tip.label) %>%  
  group_by(Taxon) %>% 
  summarise(Mean_Abundance = mean(Abundance, na.rm=TRUE))

# Merge abundance data with tree data
tree_data <- p$data
tree_data <- left_join(tree_data, otu_long, by=c("label"="Taxon"))

# Add abundance info to tips
p <- p + geom_tippoint(aes(size=Mean_Abundance), 
                       data=tree_data, 
                       alpha=0.7) +
  scale_size_continuous(range = c(1, 5), name="Relative Abundance")

# Add Genus labels to tree tips
tax_labels <- data.frame(label=rownames(tax_table_df), Genus=tax_table_df$Genus)

# Ensure tax labels only include taxa present in the tree
tax_labels <- tax_labels %>% filter(label %in% tree$tip.label)

# Merge taxonomic labels with tree data
tree_data <- left_join(tree_data, tax_labels, by="label")

# Add taxonomic labels (Genus) to tree
p <- p + geom_tiplab(aes(label=Genus), align=TRUE, size=2, hjust=1)

# Display the plot
print(p)



























































































































