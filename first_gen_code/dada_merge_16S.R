rm(list=ls())
library(readr)
library(dada2); packageVersion("dada2")

path<-"/home/bio/Genomics/dada2_github/soukaina_AGC/Soukaina-16s/fq" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files(path)
getwd()
# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq.gz", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 2)
sample.names <- sub("^[0-9]+\\.", "", sample.names)
plotQualityProfile(fnFs[1:4])

plotQualityProfile(fnRs[1:4])


####################" run trimomatic ################################


# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))



if (!file.exists("../results")) {
  dir.create("../results")
}
#out <- filterAndTrim(fnFs,filtFs, maxEE = maxEE, truncLen = truncLen, trimLeft = trimLeft)
 if (!file.exists("../results/filterAndTrim.RData")) {
   out <- filterAndTrim(
     fnFs[1:5], filtFs[1:5],
     fnRs[1:5], filtRs[1:5],
     trimLeft = c(2, 2),      # remove first 2 bases from R1 and R2
     truncLen = c(147, 147),  # keep up to position 148 for R1 and 246 for R2
     maxN = 0,
     maxEE = c(5, 8),
     truncQ = 6,
     rm.phix = TRUE,
     compress = FALSE,
     multithread = TRUE,
     verbose = TRUE
   )
  save(out, file = "../results/filterAndTrim.RData")
 } else {
   load("../results/filterAndTrim.RData")
 }
class(out) # matrix
dim(out) # 20 2
head(out)

plotQualityProfile(filtFs[1:2])


plotQualityProfile(filtRs[1:2])

errF <- learnErrors(filtFs, multithread=TRUE, nreads=1e+08,OMEGA_A=1e-04)

errR <- learnErrors(filtRs, multithread=TRUE, nreads=1e+08,OMEGA_A=1e-04)

plotErrors(errF, nominalQ=TRUE)

#filtername <- sort(list.files(file.path(path, "filtered"), pattern="_R_filt.fastq", full.names = TRUE))
## Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
#sample.names <- sapply(strsplit(basename(filtername), "_"), `[`, 1)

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
  mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, minOverlap = 8, maxMismatch = 2, ,trimOverhang=TRUE,verbose=TRUE)
  save(mergers, file = "results/mergers.RData")
} else {
  load('results/mergers.RData')
}

# Inspect the merger data.frame from the first sample
head(mergers[[1]])
#write.table(mergers, "mderge_final.txt", sep="\n")
##################################################################################################################################################################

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
  taxa <- assignTaxonomy(seqtab.nochim, "/home/bio/Genomics/dada2_github/silva/silva_nr99_v138.2_toSpecies_trainset.fa.gz", multithread=TRUE)
  # Save the object if it hasn't been saved before
  save(taxa, file = "results/taxa_silva.RData")
} else{
  load("results/taxa_silva.RData")
}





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
# Load necessary packages
library(phyloseq)
library(Biostrings)
library(dplyr)

# Import your data
taxonomy <- sorted_taxa # Adjust the file path and format as needed
count_table <- asv_tab # Adjust the file path and format as needed
asv_sequences <- asv_fasta # Adjust the file path and format as needed

# Create phyloseq object
tax_table <- tax_table(as.matrix(taxonomy))
otu_table <- otu_table(count_table, taxa_are_rows = TRUE)
ps <- phyloseq(otu_table, tax_table)

# Remove ASVs assigned to Mitochondria or Chloroplast
ps <- subset_taxa(ps, !(Order %in% c("Mitochondria", "Chloroplast")))

# Remove ASVs with NA in the Phylum column
ps <- subset_taxa(ps, !is.na(Phylum))

# Extract cleaned count table and taxonomy table
cleaned_count_table <- as(otu_table(ps), "matrix")
cleaned_taxonomy <- as(tax_table(ps), "matrix")

# Save the cleaned data
write.csv(cleaned_count_table, "results/cleaned_count_table.csv")
write.csv(cleaned_taxonomy, "results/cleaned_taxonomy.csv")

# Save the cleaned ASV sequences
cleaned_asv_names <- taxa_names(ps)
cleaned_asv_sequences <- asv_sequences[cleaned_asv_names]
writeXStringSet(cleaned_asv_sequences, "results/cleaned_asv.fa")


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


library(phyloseq)
library(stringr)
library(Biostrings)


setwd("/home/bio/Genomics/dada2_github/melvin/family")
list.files()
# ---- Load ----
asv_counts    <- read.csv("filtered_rel_mammal_otu_table.tsv", sep = "\t", row.names = 1, check.names = FALSE)
asv_taxonomy  <- read.csv("filtered_rel_mammal_taxa.with_family.tsv",   sep = ",", row.names = 1, check.names = FALSE)
metadata      <- read.csv("../metadata.csv", sep = "\t", row.names = 1, check.names = FALSE)
asv_sequences <- readDNAStringSet("filtered_rel_mammal_otu.fa")

# ---- Clean names ----
colnames(asv_counts) <- gsub("^(corn_|wheat_)", "", colnames(asv_counts))
names(asv_sequences) <- str_replace(names(asv_sequences), "^>", "")
colnames(asv_counts) <- trimws(colnames(asv_counts))
rownames(metadata)   <- trimws(rownames(metadata))

# ---- Reconcile samples ----
keep_samples <- intersect(colnames(asv_counts), rownames(metadata))
asv_counts   <- asv_counts[, keep_samples, drop = FALSE]
metadata     <- metadata[keep_samples, , drop = FALSE]

# ---- Align taxa ----
present_taxa  <- intersect(rownames(asv_counts), rownames(asv_taxonomy))
asv_counts    <- asv_counts[present_taxa, , drop = FALSE]
asv_taxonomy  <- asv_taxonomy[present_taxa, , drop = FALSE]

present_seqs  <- intersect(rownames(asv_counts), names(asv_sequences))
asv_counts    <- asv_counts[present_seqs, , drop = FALSE]
asv_taxonomy  <- asv_taxonomy[present_seqs, , drop = FALSE]
asv_sequences <- asv_sequences[present_seqs]

# ---- Build phyloseq ----
OTU  <- otu_table(as.matrix(asv_counts), taxa_are_rows = TRUE)
TAX  <- tax_table(as.matrix(asv_taxonomy))
META <- sample_data(metadata)

physeq <- phyloseq(OTU, TAX, META, refseq(asv_sequences))


# ---- Keep your two filtering lines exactly ----
# Remove Chloroplast and Mitochondria
physeq_filtered <- subset_taxa(physeq, !(Order == "Chloroplast" | Family == "Mitochondria" | Genus == "g_Homo" | Species == "s_Homo"))

# Remove ASVs with NA in Phylum
physeq_filtered <- subset_taxa(physeq_filtered, !(is.na(Phylum) | Phylum == ""))

# ---- Save ----
saveRDS(physeq_filtered, "phyloseq_obj_mammal.rds")

