###############################################################################
# DADA2 SINGLE-END (R1 ONLY) PIPELINE
# V3-V4 dataset sequenced with only 150 cycles
###############################################################################

rm(list = ls())

library(dada2)
library(readr)

options(mc.cores = 4)

###############################################################################
# PATHS
###############################################################################

path <- "/home/bio/Genomics/dada2_github/soukaina_AGC/Soukaina-16s/fq"

setwd(path)

dir.create("../results", showWarnings = FALSE)
dir.create(file.path(path, "filtered"), showWarnings = FALSE)

###############################################################################
# INPUT FILES
###############################################################################

fnFs <- sort(
  list.files(
    path,
    pattern = "_R1_001.fastq.gz$",
    full.names = TRUE
  )
)

sample.names.raw <- sub(
  "_R1_001.fastq.gz$",
  "",
  basename(fnFs)
)

filtFs <- file.path(
  path,
  "filtered",
  paste0(sample.names.raw, "_F_filt.fastq.gz")
)

names(filtFs) <- sample.names.raw

cat("Raw samples:", length(fnFs), "\n")

###############################################################################
# QUALITY PROFILE
###############################################################################

plotQualityProfile(fnFs[1:min(4, length(fnFs))])

###############################################################################
# FILTERING
###############################################################################

if (!file.exists("../results/filterAndTrim.RData")) {
  
  out <- filterAndTrim(
    fnFs,
    filtFs,
    truncLen = 148,
    maxEE = 6,
    truncQ = 6,
    rm.phix = TRUE,
    multithread = 4,
    compress = TRUE
  )
  
  save(out, file = "../results/filterAndTrim.RData")
  
} else {
  
  load("../results/filterAndTrim.RData")
  
}

print(dim(out))
head(out)

###############################################################################
# REBUILD FILTERED FILE LIST
###############################################################################

filtFs <- sort(
  list.files(
    file.path(path, "filtered"),
    pattern = "_F_filt.fastq.gz$",
    full.names = TRUE
  )
)

sample.names <- sub(
  "_F_filt.fastq.gz$",
  "",
  basename(filtFs)
)

names(filtFs) <- sample.names

cat("Filtered samples:", length(filtFs), "\n")

###############################################################################
# LEARN ERRORS
###############################################################################

if (!file.exists("../results/errF.RData")) {
  
  errF <- learnErrors(
    filtFs,
    multithread = 4
  )
  
  save(errF, file = "../results/errF.RData")
  
} else {
  
  load("../results/errF.RData")
  
}

plotErrors(errF, nominalQ = TRUE)

###############################################################################
# DADA
###############################################################################

if (!file.exists("../results/dadaFs.RData")) {
  
  dadaFs <- dada(
    filtFs,
    err = errF,
    multithread = 4
  )
  
  names(dadaFs) <- sample.names
  
  save(dadaFs, file = "../results/dadaFs.RData")
  
} else {
  
  load("../results/dadaFs.RData")
  
}

###############################################################################
# SEQUENCE TABLE
###############################################################################

if (!file.exists("../results/seqtab.RData")) {
  
  seqtab <- makeSequenceTable(dadaFs)
  
  save(seqtab, file = "../results/seqtab.RData")
  
} else {
  
  load("../results/seqtab.RData")
  
}

cat("Sequence table dimensions:\n")
print(dim(seqtab))

table(nchar(getSequences(seqtab)))

###############################################################################
# CHIMERA REMOVAL
###############################################################################

if (!file.exists("../results/seqtab.nochim.RData")) {
  
  seqtab.nochim <- removeBimeraDenovo(
    seqtab,
    method = "consensus",
    multithread = 4,
    verbose = TRUE
  )
  
  save(seqtab.nochim, file = "../results/seqtab.nochim.RData")
  
} else {
  
  load("../results/seqtab.nochim.RData")
  
}

cat("Nonchim dimensions:\n")
print(dim(seqtab.nochim))

cat("Fraction nonchim:\n")
print(sum(seqtab.nochim) / sum(seqtab))

###############################################################################
# SAVE ASV COUNT TABLE WITH SEQUENCES
###############################################################################

transposed_data <- t(seqtab.nochim)

index <- rownames(transposed_data)

transposed <- cbind(
  transposed_data,
  index
)

write.table(
  transposed,
  "../results/ASVs_counts_SEQ.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = TRUE,
  row.names = FALSE
)

###############################################################################
# READ TRACKING
###############################################################################

getN <- function(x) sum(getUniques(x))

# Convert raw names to S1, S2, S3 ... format
out.df <- data.frame(
  sample = sub("^.*_(S[0-9]+)_L001$", "\\1", sample.names.raw),
  trim_dada_input = out[,1],
  filtered = out[,2],
  stringsAsFactors = FALSE
)

dada.df <- data.frame(
  sample = names(dadaFs),
  dada_f = sapply(dadaFs, getN),
  stringsAsFactors = FALSE
)

nochim.df <- data.frame(
  sample = rownames(seqtab.nochim),
  nonchim = rowSums(seqtab.nochim),
  stringsAsFactors = FALSE
)

summary_tab <- merge(out.df, dada.df, by = "sample")
summary_tab <- merge(summary_tab, nochim.df, by = "sample")

summary_tab$final_perc_reads_retained <-
  round(summary_tab$nonchim /
          summary_tab$trim_dada_input * 100, 1)

summary_tab <- summary_tab[order(
  as.numeric(sub("S", "", summary_tab$sample))
), ]

write.table(
  summary_tab,
  "../results/read-count-tracking.tsv",
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)

print(summary_tab)

###############################################################################
# TAXONOMY
###############################################################################

if (!file.exists("../results/taxa_silva.RData")) {
  
  taxa <- assignTaxonomy(
    seqtab.nochim,
    "/home/bio/Genomics/dada2_github/silva/silva_nr99_v138.2_toGenus_trainset.fa.gz",
    multithread = 4
  )
  
  save(
    taxa,
    file = "../results/taxa_silva.RData"
  )
  
} else {
  
  load("../results/taxa_silva.RData")
  
}

###############################################################################
# ASV FASTA
###############################################################################

asv_seqs <- colnames(seqtab.nochim)

asv_headers <- paste0(
  ">ASV_",
  seq_len(ncol(seqtab.nochim))
)

asv_fasta <- c(
  rbind(
    asv_headers,
    asv_seqs
  )
)

write(
  asv_fasta,
  "../results/ASVs.fa"
)

###############################################################################
# ASV LOOKUP TABLE
###############################################################################

df <- data.frame(
  ASV = gsub(">", "", asv_headers),
  index = asv_seqs,
  stringsAsFactors = FALSE
)

###############################################################################
# ASV COUNT TABLE
###############################################################################

asv_tab <- t(seqtab.nochim)

rownames(asv_tab) <- gsub(
  ">",
  "",
  asv_headers
)

write.table(
  asv_tab,
  "../results/ASVs_counts.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

###############################################################################
# TAXONOMY TABLE
###############################################################################

taxa.df <- data.frame(
  index = rownames(taxa),
  taxa,
  stringsAsFactors = FALSE
)

merged_taxa <- merge(
  df,
  taxa.df,
  by = "index"
)

numeric_values <- as.integer(
  sub(
    "ASV_",
    "",
    merged_taxa$ASV
  )
)

sorted_taxa <- merged_taxa[
  order(numeric_values),
]

rownames(sorted_taxa) <- NULL

sorted_taxa <- sorted_taxa[
  ,
  c(2:ncol(sorted_taxa), 1)
]

sorted_taxa <- sorted_taxa[
  ,
  !colnames(sorted_taxa) %in% "index"
]

write.table(
  sorted_taxa,
  "../results/ASVs_taxonomy.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

###############################################################################
# FINAL CHECK
###############################################################################

cat("\n")
cat("Raw FASTQs      :", length(fnFs), "\n")
cat("Filtered FASTQs :", length(filtFs), "\n")
cat("DADA samples    :", length(dadaFs), "\n")
cat("Seqtab samples  :", nrow(seqtab), "\n")
cat("Nochim samples  :", nrow(seqtab.nochim), "\n")
cat("ASVs            :", ncol(seqtab.nochim), "\n")
cat("\nPipeline completed successfully.\n")

