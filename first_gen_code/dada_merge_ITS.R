
rm(list=ls())

library(readr)
library(dada2); packageVersion("dada2")
path<-"/home/bio/Genomics/dada2_github/bulbul/soya_ITS" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files(path)
getwd()
# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2.fastq.gz", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

plotQualityProfile(fnFs[1:3])

plotQualityProfile(fnRs[1:3])

####################" run trimomatic ################################


# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))

######################################################################################################################################################################
######################################################################################################################################################################
#filtFs <- sort(list.files(paste0(path, "/filtered"),pattern="_F_filt.fastq.gz", full.names = TRUE))
#filtRs <- sort(list.files(paste0(path, "/filtered"), pattern="_R_filt.fastq.gz", full.names = TRUE))
#sample.names <- sapply(strsplit(basename(filtFs), "_"), `[`, 1)
#names(filtFs) <- sample.names
#names(filtRs) <- sample.names



if (!file.exists("results")) {
  dir.create("results")
}
#out <- filterAndTrim(fnFs,filtFs, maxEE = maxEE, truncLen = truncLen, trimLeft = trimLeft)
if (!file.exists("results/filterAndTrim.RData")) {
  out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,  minLen=50,maxN=0, maxEE=c(3,5), truncQ=2, rm.phix=TRUE,compress=TRUE,multithread=TRUE) # On Windows set multithread=FALSE ,trimRight=c(20,30) truncLen=c(240,220),
  
  save(out, file = "results/filterAndTrim.RData")
} else {
  load("results/filterAndTrim.RData")
}
filtFs <- sort(list.files(paste0(path, "/filtered"),pattern="_F_filt.fastq.gz", full.names = TRUE))
filtRs <- sort(list.files(paste0(path, "/filtered"), pattern="_R_filt.fastq.gz", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(filtFs), "_"), `[`, 1)
class(out) # matrix
out.df<-as.data.frame(out)
out.df$ratio<-(out.df$reads.out/out.df$reads.in)
head(out.df)
mean(out.df$ratio)
dim(out) # 20 2


head(out)

plotQualityProfile(filtFs[1:3])

plotQualityProfile(filtRs[1:3])

errF <- learnErrors(filtFs, multithread=TRUE)

errR <- learnErrors(filtRs, multithread=TRUE)

plotErrors(errF, nominalQ=TRUE)


## Inferring ASVs

if (!file.exists("results/derep_forward.RData")) {

  dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
  save(dadaFs, file = "results/derep_forward.RData")
} else {
  load('results/derep_forward.RData')
}
##
if (!file.exists("results/derep_reverse.RData")) {
  
  dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
  save(dadaRs, file = "results/derep_reverse.RData")
} else {
  load('results/derep_reverse.RData')
}



dadaFs[[1]]

if (!file.exists("results/mergers.RData")) {
  mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs,  minOverlap = 8, maxMismatch = 1,justConcatenate = TRUE, ,trimOverhang=TRUE,verbose=TRUE)
  save(mergers, file = "results/mergers.RData")
} else {
  load('results/mergers.RData')
}

# Inspect the merger data.frame from the first sample
head(mergers[[1]])
#write.table(mergers, "mderge_final.txt", sep="\n")
##################################################################################################################################################################
#######################################"
#use this only if working with forword#
######################################
if (!file.exists("results/seqtab.RData")) {
  seqtab <- makeSequenceTable(dadaFs)
  save(seqtab, file = "results/seqtab.RData")
} else {
  load('results/seqtab.RData')
}
####################################
if (!file.exists("results/seqtab.RData")) {
  seqtab <- makeSequenceTable(mergers)
  save(seqtab, file = "results/seqtab.RData")
} else {
  load('results/seqtab.RData')
}
dim(seqtab)
#  if (!file.exists("results/collapseNoMismatch.RData")) {
#    OTU_TEST<-collapseNoMismatch(seqtab)
#    save(OTU_TEST, file = "results/collapseNoMismatch.RData")
#  } else {
#    load("results/collapseNoMismatch.RData")
#  }
# # transpose the data
# transposed_data <- t(OTU_TEST)
# ASV <- row.names(transposed_data)
# transposed <- cbind(transposed_data, ASV)
# #save the data
# write.table(transposed, "results/ASVs_counts_SEQ_collapseNoMismatch.tsv", sep = "\t", quote = FALSE, col.names = TRUE, row.names = FALSE)
table(nchar(getSequences(seqtab)))

if (!file.exists("results/seqtab.nochim.RData")) {
  seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
  save(seqtab.nochim, file = "results/seqtab.nochim.RData")
  
} else{
  load("results/seqtab.nochim.RData")
}
dim(seqtab.nochim)

sum(seqtab.nochim)/sum(seqtab)
transposed_data <- t(seqtab.nochim)
index <- row.names(transposed_data)
transposed <- cbind(transposed_data, index)
#save the data
write.table(transposed, "results/ASVs_counts_SEQ.csv", sep = "\t", quote = FALSE, col.names = TRUE, row.names = FALSE)


getN <- function(x) sum(getUniques(x))

# making a little table
summary_tab <- data.frame(row.names=sample.names, trim_dada_input=out[,1],
                          filtered=out[,2], dada_f=sapply(dadaFs, getN),
                          dada_r=sapply(dadaRs, getN), merged=sapply(mergers, getN),
                          nonchim=rowSums(seqtab.nochim),
                          final_perc_reads_retained=round(rowSums(seqtab.nochim)/out[,1]*100, 1))

summary_tab

write.table(summary_tab, "results/read-count-tracking.tsv", quote=FALSE, sep="\t", col.names=NA)

#taxonomy with silva 

if (!file.exists("results/taxa_silva.RData")) {
  taxa <- assignTaxonomy(seqtab.nochim, "~/Genomics/dada2_github/silva/UNITE-25.07.2023.fasta", multithread=TRUE)
  # Save the object if it hasn't been saved before
  save(taxa, file = "results/taxa_silva.RData")
} else{
  load("results/taxa_silva.RData")
}

################################################ ADD speiece ########################################################
 if (!file.exists("results/taxa_silva_sp.RData")) {
   taxa_sp <- addSpecies(taxa, "~/Genomics/silva/silva_species_assignment_v138.1.fa")
   # Save the object if it hasn't been saved before
   save(taxa_sp, file = "results/taxa_silva_sp.RData")
 } else {
   load("results/taxa_silva.RData")
 }


#library(DECIPHER); packageVersion("DECIPHER")
#if (!file.exists("results/taxa_DECIPHER.RData")) {
#dna <- DNAStringSet(getSequences(seqtab.nochim)) # Create a DNAStringSet from the ASVs
#load("~/Genomics/silva/UNITE_v2021_May2021.RData") # CHANGE TO THE PATH OF YOUR TRAINING SET
#ids <- IdTaxa(dna, trainingSet, strand="top", processors=4, verbose=FALSE) # use all processors
#ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species") # ranks of interest
# Convert the output object of class "Taxa" to a matrix analogous to the output from assignTaxonomy
#taxid <- t(sapply(ids, function(x) {
#  m <- match(ranks, x$rank)
#  taxa <- x$taxon[m]
#  taxa[startsWith(taxa, "unclassified_")] <- NA
#  taxa
#}))
#colnames(taxid) <- ranks; rownames(taxid) <- getSequences(seqtab.nochim)
#write.table(taxa, "results/DECIPHER_taxa.txt", sep="\t")

#save(taxa_sp, file = "results/taxa_DECIPHER.RData")
#} else {
#  load("results/taxa_DECIPHER.RData")
#}
  




asv_seqs <- colnames(seqtab.nochim)
asv_headers <- vector(dim(seqtab.nochim)[2], mode="character")

for (i in 1:dim(seqtab.nochim)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep="_")
}

# making and writing out a fasta of our final ASV seqs:
asv_fasta <- c(rbind(asv_headers, asv_seqs))
df <- data.frame(ASV = asv_headers, index = asv_seqs)
df$ASV <- gsub(">", "", df$ASV)
write(asv_fasta, "results/ASVs.fa")

# count table:
asv_tab <- t(seqtab.nochim)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, "results/ASVs_counts.csv", sep="\t", quote=F, col.names=NA)


# tax table:
# creating table of taxonomy and setting any that are unclassified as "NA"
#################################################################################################
index <- row.names(taxa)
transposed_taxa <- cbind( index,taxa)
merged_taxa <- merge(df, transposed_taxa, by = "index")
#sorted_taxa <- merged_taxa[order(merged_taxa$index), ]
numeric_values <- as.integer(sub("ASV_", "", merged_taxa$ASV))
# Sort the column based on the numeric values
sorted_taxa <- merged_taxa[order(numeric_values), ]
# Reset row names if desired
row.names(sorted_taxa) <- NULL
sorted_taxa <- sorted_taxa[, c(2:length(sorted_taxa), 1)]
write.table(sorted_taxa, "results/ASVs_taxonomy.csv", sep = "\t", quote=F, col.names=NA)


###############################################################################
# ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")
# asv_tax <- t(sapply(tax_info, function(x) {
#   m <- match(ranks, x$rank)
#   taxa <- x$taxon[m]
#   taxa[startsWith(taxa, "unclassified_")] <- NA
#   taxa
# }))
# colnames(asv_tax) <- ranks
# rownames(asv_tax) <- gsub(pattern=">", replacement="", x=asv_headers)



## Removing likely contaminants 
library(decontam); packageVersion("decontam") # 1.1.2 when this was initially put together, though might be different in the binder or conda installation, that's ok!

colnames(asv_tab) # our blanks are the first 4 of 20 samples in this case
vector_for_decontam <- c(rep(TRUE, 3), rep(FALSE, 5))
if (!file.exists("results/contam_df.RData")) {
  contam_df <- isContaminant(t(asv_tab), neg=vector_for_decontam)
  save(contam_df, file = "results/contam_df.RData")
} else {
  load("results/contam_df.RData")
}
table(contam_df$contaminant) # identified 6 as contaminants

## don't worry if the numbers vary a little, this might happen due to different versions being used 
## from when this was initially put together

# getting vector holding the identified contaminant IDs
contam_asvs <- row.names(contam_df[contam_df$contaminant == TRUE, ])

# making new fasta file
contam_indices <- which(asv_fasta %in% paste0(">", contam_asvs))
dont_want <- sort(c(contam_indices, contam_indices + 1))
asv_fasta_no_contam <- asv_fasta[- dont_want]

# making new count table
asv_tab_no_contam <- asv_tab[!row.names(asv_tab) %in% contam_asvs, ]

# making new taxonomy table
asv_tax_no_contam_seq <- sorted_taxa[!sorted_taxa$ASV %in% contam_asvs, ]

asv_tax_no_contam  <- subset(asv_tax_no_contam_seq, select = -index)


## and now writing them out to files
write(asv_fasta_no_contam, "results/ASVs-no-contam.fa")
write.table(asv_tab_no_contam, "results/ASVs_counts-no-contam.tsv",
            sep="\t", quote=F, col.names=NA)

write.table(asv_tax_no_contam, "results/ASVs_taxonomy-no-contam.tsv",
            sep="\t", quote=FALSE,  row.names=FALSE)



write.table(asv_tax_no_contam_seq, "results/ASVs_taxonomy-no-contam_seq.tsv",
            sep="\t", quote=F, col.names=NA)
######################################################################################dada2 is finish #########################################################################
library(ggplotify)
library(tidyverse) ; packageVersion("tidyverse") # 1.3.1
library(phyloseq) ; packageVersion("phyloseq") # 1.22.3
library(vegan) ; packageVersion("vegan") # 2.5.4
library(DESeq2) ; packageVersion("DESeq2") # 1.18.1
library(dendextend) ; packageVersion("dendextend") # 1.10.0
library(viridis) ; packageVersion("viridis") # 0.5.1
library(Biostrings); packageVersion("Biostrings")
library(ggplot2); packageVersion("ggplot2")
library(phangorn)
library(msa) 
library(ape)

theme_set(theme_bw())
#######################################################phyloseq bioconductor tutorial ############################################
###################################################### build tree ###############################################################

############################################################################################################


taxa_data<-read.csv("results/ASVs_taxonomy_filtered.csv",sep = ",")
asv_data<- read.csv("results/ASVs_counts_filtered.csv",sep = ",")
#metadata <-read.delim("metadata.csv")
metadata <-read.csv("results/metadata.csv",sep = ",")
asv_data <- asv_data %>%tibble::column_to_rownames("ASV") 

taxa_data <- taxa_data %>% tibble::column_to_rownames("ASV")

metadata <- metadata %>% tibble::column_to_rownames("sample") 

asv_data <- as.matrix(asv_data)
taxa_data <- as.matrix(taxa_data)

OTU = otu_table(asv_data, taxa_are_rows = TRUE)
TAX = tax_table(taxa_data)
samples = sample_data(metadata)
carbom <- phyloseq(OTU, TAX, samples)
############################################ METHOD 2 bUILD TREE #############################################

random_tree = rtree(ntaxa(carbom), rooted=TRUE, tip.label=taxa_names(carbom))
pdf("results/tree_plot.pdf",width = 80 , height = 180 )
plot(random_tree)
dev.off()

########################################### Update physeq Object #############################################
physeq_obj = phyloseq(OTU, TAX, samples, random_tree)
physeq_obj
rank_names(physeq_obj)
sample_variables(carbom)
if (!file.exists("results/physeq_obj.RData")) {
  physeq_obj = phyloseq(OTU, TAX, samples, random_tree)
  save(physeq_obj, file = "results/physeq_obj.RData")
} else {
  load("results/physeq_obj.RData")
}

###################################################################################################################################################
total = median(sample_sums(physeq_obj))
standf = function(x, t=total) round(t * (x / sum(x)))
#carbom = transform_sample_counts(carbom, standf)
##################################################################################################################################################
# save the taxa bar plot
for (rank  in rank_names(physeq_obj)){ 
  plots <- plot_bar(physeq_obj, fill = rank) 
  ggsave(filename = paste0("results/taxa_bar_filtered", rank, ".png"), plot = plots,width = 34 , height = 20 ,units = "in" ,dpi = 400)
}

plots_sep <- plot_bar(physeq_obj, fill="Phylum") + facet_wrap(~Environment, scales= "free_x", nrow=1)
ggsave(filename = "results/taxa_bar__filtered.png", plot = plots_sep,width = 20 , height = 15 ,units = "in" ,dpi = 300)
################################################################################################
carbom_fraction <- merge_samples(physeq_obj, "Environment")
plots_sep <- plot_bar(carbom_fraction, fill = "Phylum") + 
  geom_bar(aes(color=Phylum, fill=Phylum), stat="identity", position="stack")
ggsave(filename = "results/taxa_bar__filteredvariable.png", plot = plots_sep,width = 20 , height = 15 ,units = "in" ,dpi = 300)

################################################################################################

richness_plot <- plot_richness(physeq_obj, measures=c("Simpson", "Shannon"))
ggsave(filename = "results/richness.png", plot = richness_plot, dpi = 300)

richness_plot_alt <- plot_richness(physeq_obj, measures=c("Simpson", "Shannon"), x="Block", color="Environment")
ggsave(filename = "results/richness__filteredplot_env.png", plot = richness_plot_alt, dpi = 300)
#################################################################################################

carbom_abund <- filter_taxa(physeq_obj, function(x) sum(x > total*0.20) > 0, TRUE)



heatmap_plot <- plot_heatmap(carbom_abund, method = "NMDS", distance = "bray")




ggsave(filename = "results/heatmap_plot.png", plot = heatmap_plot, dpi = 300)


heatmap_class <- plot_heatmap(carbom_abund, method = "MDS", distance = "bray", 
             taxa.label = "Class", taxa.order = "Class", 
             trans=NULL, low="beige", high="red", na.value="beige")


ggsave(filename = "results/heatmap_plot_class.png", plot = heatmap_class, dpi = 300)


###################################################################################################
physeq_obj.ord <- ordinate(physeq_obj, "NMDS", "bray")
ordination_1 <- plot_ordination(physeq_obj, physeq_obj.ord, type="taxa", color="Class", shape= "Phylum", 
                title="ASVs")
ggsave(filename = "results/ordination_1.png", plot = ordination_1,width = 20 , height = 15 ,units = "in" ,dpi = 500)

###############
ordination_2 <- plot_ordination(physeq_obj, physeq_obj.ord, type="taxa", color="Class", 
                title="ASVs", label="Class") + 
  facet_wrap(~Phylum, 3)
ggsave(filename = "results/ordination_2.png", plot = ordination_2, width = 30 , height = 15 ,units = "in" ,dpi = 500)

##################
ordination_3 <- plot_ordination(physeq_obj, physeq_obj.ord, type="samples", color="acidity", 
                shape="level", title="Samples") + geom_point(size=3)

ggsave(filename = "results/ordination_3_acidity.png", plot = ordination_3,width = 20 , height = 15 ,units = "in" ,dpi = 300)
##################
plot_ordination(physeq_obj, physeq_obj.ord, type="split", color="Phylum", 
                shape="level", title="biplot", label = "DO") +  
  geom_point(size=3)


plot_net(physeq_obj, distance = "(A+B-2*J)/(A+B)", type = "taxa", 
         maxdist = 0.7, color="Phylum", point_label="Order")


plot_net(carbom_abund, distance = "(A+B-2*J)/(A+B)", type = "taxa", 
         maxdist = 0.8, color="Class", point_label="Genus") 





















