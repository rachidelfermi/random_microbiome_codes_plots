# ================================
# Haplotype network (your data only)
# ================================

# Core tidy & IO
suppressPackageStartupMessages({
  library(tidyverse)
  library(magrittr)
  library(fs)
  # Phyloseq & ecology
  library(phyloseq)
  library(vegan)
  # Stats & comparisons (installed per your stack)
  library(EasyStat)
  library(ggsignif)
  # Plotting & helpers
  library(ggClusterNet)
  library(ggtree); library(ggtreeExtra)
  library(ggstar); library(ggnewscale)
  library(RColorBrewer)
  # Sequences & haplotype network
  library(Biostrings)
  library(DECIPHER)
  library(ape)
  library(pegas)
})

# ----------------
# Parameters
# ----------------
path <- "/home/bio/Genomics/dada2_github/melvin/species"  # <- change if needed
setwd(path)
ps <- base::readRDS("phyloseq_obj_12S.rds")
method <-  "12s"
TARGET_GENUS   <- "Pundamilia"   # "Haplochromis" | "Oreochromis" | "Pundamilia"
TARGET_SPECIES <- NA_character_    # e.g. "Haplochromis burtoni"; keep NA to use genus only
GROUP_VAR      <- "Location"    # column in sample_data(ps), e.g. "Location", "Campaign", etc.

# Control handling
EXCLUDE_CONTROLS <- TRUE           # remove controls from pies/legend (recommended for main figure)
CONTROL_PATTERNS <- c("negative control","positive control","control","blank","nc","pc")

# Plot cosmetics
LABEL_NODES <- FALSE               # show haplotype IDs on nodes (can clutter)
result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
OUTDIR <- paste(result_path,"/haplo_networks",sep = "")
fs::dir_create(OUTDIR)


# ----------------
# Helpers
# ----------------
norm_lab <- function(x){
  x2 <- trimws(as.character(x))
  x2 <- gsub("_", " ", x2, fixed = TRUE)
  x2 <- gsub("\\s+", " ", x2)
  x2
}

# ----------------
# Basic checks
# ----------------
if (is.null(tax_table(ps))) stop("phyloseq object has no tax_table().")
tt <- as.data.frame(as.matrix(tax_table(ps)), stringsAsFactors = FALSE)
if (is.null(sample_data(ps))) stop("phyloseq object has no sample_data().")
smd <- as.data.frame(sample_data(ps))
if (!GROUP_VAR %in% colnames(smd)) stop(sprintf("GROUP_VAR '%s' not found in sample_data.", GROUP_VAR))

# ----------------
# 1) Subset to target genus/species
# ----------------
gen_col <- grep("^Genus$", colnames(tt), ignore.case = TRUE, value = TRUE)
sp_col  <- grep("^Species$", colnames(tt), ignore.case = TRUE, value = TRUE)
if (!length(gen_col)) stop("No 'Genus' column detected in tax_table().")

ids_genus <- rownames(tt)[tt[[gen_col]] %in% TARGET_GENUS]
if (!is.na(TARGET_SPECIES) && length(sp_col)) {
  ids_species <- rownames(tt)[tt[[sp_col]] %in% TARGET_SPECIES]
  target_taxa <- intersect(ids_genus, ids_species)
  tax_label <- gsub(" ", "_", TARGET_SPECIES)
} else {
  target_taxa <- ids_genus
  tax_label <- TARGET_GENUS
}
if (length(target_taxa) < 2) stop(sprintf("Not enough OTUs for %s (need >=2). Found: %d", tax_label, length(target_taxa)))

ps_sub <- prune_taxa(target_taxa, ps)

# ----------------
# 2) Get sequences for these OTUs
# ----------------
seqs <- NULL
if (!is.null(refseq(ps_sub))) {
  seqs <- refseq(ps_sub)
  if (!inherits(seqs, "DNAStringSet")) seqs <- DNAStringSet(as.character(seqs))
} else {
  taxa_as_seq <- taxa_names(ps_sub)
  if (all(grepl("^[ACGTN-]+$", taxa_as_seq))) {
    seqs <- DNAStringSet(taxa_as_seq); names(seqs) <- taxa_names(ps_sub)
  } else stop("No sequences found (refseq is NULL and taxa_names are not sequences).")
}
seqs <- seqs[names(seqs) %in% taxa_names(ps_sub)]
if (length(seqs) < 2) stop("Fewer than 2 sequences after filtering.")

# ----------------
# 3) Multiple sequence alignment
# ----------------
set.seed(1)
aln <- DECIPHER::AlignSeqs(seqs, verbose = FALSE)
aln_mat <- as.matrix(aln)      # characters
dnabin  <- ape::as.DNAbin(aln_mat)

# ----------------
# 4) Haplotype calling & network
# ----------------
hap <- pegas::haplotype(dnabin)
net <- pegas::haploNet(hap)
hap_idx <- attr(hap, "index")
hap_levels <- paste0("H", seq_along(hap_idx))

# OTU -> haplotype map
otu_to_hap <- setNames(rep(NA_character_, nrow(dnabin)), rownames(dnabin))
for (i in seq_along(hap_idx)) otu_to_hap[ hap_idx[[i]] ] <- hap_levels[i]
otu_to_hap <- tibble(OTU = names(otu_to_hap), Haplotype = unname(otu_to_hap))

# ----------------
# 5) Pies by group with control handling
# ----------------
otu_tab <- as(otu_table(ps_sub), "matrix")
if (!taxa_are_rows(ps_sub)) otu_tab <- t(otu_tab)

meta <- smd[colnames(otu_tab), , drop = FALSE]
if (!identical(rownames(meta), colnames(otu_tab))) {
  meta <- meta[match(colnames(otu_tab), rownames(meta)), , drop = FALSE]
}

grp_norm  <- norm_lab(meta[[GROUP_VAR]])
grp_lower <- tolower(grp_norm)
is_ctrl <- Reduce(`|`, lapply(CONTROL_PATTERNS, function(p) grepl(p, grp_lower, fixed = TRUE)))

if (EXCLUDE_CONTROLS) {
  keep_cols <- which(!is_ctrl)
  if (!length(keep_cols)) stop("All samples matched as controls; nothing to plot. Adjust CONTROL_PATTERNS or set EXCLUDE_CONTROLS=FALSE.")
  otu_tab <- otu_tab[, keep_cols, drop = FALSE]
  grp_norm <- grp_norm[keep_cols]
}

grp_levels <- sort(unique(grp_norm))
pie_mat <- matrix(0, nrow = length(hap_levels), ncol = length(grp_levels),
                  dimnames = list(hap_levels, grp_levels))

otu_hap_vec <- setNames(otu_to_hap$Haplotype, otu_to_hap$OTU)
otu_hap <- otu_hap_vec[rownames(otu_tab)]

for (h in hap_levels) {
  otus_h <- names(otu_hap)[otu_hap == h]
  if (length(otus_h)) {
    sub <- otu_tab[otus_h, , drop = FALSE] %>% as.matrix()
    sub <- if (nrow(sub) > 1) colSums(sub) else as.numeric(sub)
    pie_mat[h, ] <- tapply(sub, grp_norm, sum, default = 0)
  }
}

node_sizes <- rowSums(pie_mat); node_sizes[node_sizes == 0] <- 1
size_scale <- sqrt(node_sizes)

# Colors
pal <- RColorBrewer::brewer.pal(max(3, min(8, length(grp_levels))), "Set2")
col_vec <- setNames(pal[seq_along(grp_levels)], grp_levels)

# ----------------
# 6) Diversity summaries
# ----------------
Hd <- pegas::hap.div(dnabin)
Pi <- pegas::nuc.div(dnabin)
div_df <- tibble(
  Taxon = tax_label,
  n_OTUs = nrow(dnabin),
  n_Haplotypes = length(hap_levels),
  Haplotype_diversity_Hd = round(Hd, 4),
  Nucleotide_diversity_Pi = round(Pi, 6)
)
# ----------------
# 7) testing
# ----------------
table_samples <- table(grp_norm)
table_samples
# total reads per sample for the pruned object
reads_per_sample <- colSums(otu_tab)
# total reads per group
reads_per_group  <- tapply(reads_per_sample, grp_norm, sum)
reads_per_group


# ----------------
# 7) Plot & export (colored pies fixed)
# ----------------
suffix <- if (EXCLUDE_CONTROLS) "_noControls" else ""
pdf_file <- file.path(OUTDIR, paste0("haplonet_", tax_label, "_by_", GROUP_VAR, method, ".pdf"))
png_file <- file.path(OUTDIR, paste0("haplonet_", tax_label, "_by_", GROUP_VAR, method, ".jpeg"))

plot_fun <- function() {
  # The 'bg' argument defines colors for slices when a pie matrix is used
  xy <- plot(net,
             size = size_scale,
             pie  = pie_mat,
             bg   = unname(col_vec),   # <---- key change: color the pies
             show.mutation = TRUE,
             scale.ratio = 0.5,
             labels = FALSE,
             lwd = 1.2)
  
  if (isTRUE(LABEL_NODES)) text(xy, labels = rownames(pie_mat), cex = 0.7)
  
  legend("topleft",
         legend = names(col_vec),
         pt.bg = unname(col_vec),
         pch = 21, pt.cex = 1.5, bty = "n",
         title = GROUP_VAR)
  
  title(main = paste0("Haplotype network: ", tax_label))
}

grDevices::pdf(pdf_file, width = 8, height = 6); plot_fun(); grDevices::dev.off()
grDevices::png(png_file, width = 1400, height = 1000, res = 160); plot_fun(); grDevices::dev.off()


# ----------------
# 8) Tables for manuscript
# ----------------
# Haplotype representative sequences (first sequence of each hap)
hap_dna <- DNAStringSet(lapply(seq_along(hap_idx), function(i) DNAString(paste0(as.character(aln[hap_idx[[i]][1]])))))
names(hap_dna) <- hap_levels
Biostrings::writeXStringSet(hap_dna, filepath = file.path(OUTDIR, paste0("haplotypes_", tax_label,method, ".fasta")), width = 80)

write.csv(otu_to_hap, file.path(OUTDIR, paste0("otu_to_haplotype_", tax_label,method, ".csv")), row.names = FALSE)
write.csv(as.data.frame(pie_mat) %>% rownames_to_column("Haplotype"),
          file.path(OUTDIR, paste0("haplotype_group_counts_", tax_label, "_by_", GROUP_VAR, method, ".csv")),
          row.names = FALSE)
write.csv(div_df, file.path(OUTDIR, paste0("diversity_summary_", tax_label, method,".csv")), row.names = FALSE)

# ----------------
# 9) Console summary
# ----------------
message("=== Haplotype network complete ===")
message("Taxon: ", tax_label,
        " | OTUs: ", nrow(dnabin),
        " | Haplotypes: ", length(hap_levels),
        " | Hd: ", round(Hd, 4),
        " | Pi: ", round(Pi, 6))
message("Outputs -> ", OUTDIR)
message("Plots: ", basename(pdf_file), " ; ", basename(png_file))

