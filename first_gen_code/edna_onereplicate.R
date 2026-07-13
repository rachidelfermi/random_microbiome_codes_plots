# Data wrangling
library(tidyverse)
library(magrittr)
library(fs)
# Phyloseq & ecology
library(phyloseq)
library(vegan)
# Stats & comparisons
library(EasyStat)             # MuiaovMcomper2()
library(ggsignif)             # significance annotations
# Plotting & themes
library(ggClusterNet)         # vegan_otu(), ordination wrappers
library(ggtree); library(ggtreeExtra)
library(ggstar); library(ggnewscale)
library(RColorBrewer)

path<-"/home/bio/Genomics/dada2_github/melvin/species" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()
ps <- base::readRDS("phyloseq_obj_12S.rds")
group <- "Location"
sample_data(ps)$Group <- sample_data(ps)[[group]]
sample_data(ps)$Group <- trimws(sample_data(ps)$Group)
phyloseq::sample_data(ps)$Group %>%unique()
ps <- prune_samples(sample_sums(ps) > 100, ps)
ps <- subset_samples(ps, !(Group %in% c("Negative Control", "Negative control", "Positive control")))
ps_fix <- ps
alpha <- estimate_richness(ps_fix, measures = c("Observed","Shannon","Simpson","Chao1"))
alpha <- cbind(sample_data(ps_fix), alpha)
head(alpha)
set.seed(1)
ps_rare <- rarefy_even_depth(ps_fix, rngseed = 1, sample.size = min(sample_sums(ps_fix)), verbose = FALSE)
estimate_richness(ps_rare, measures = c("Observed","Shannon","Simpson"))

library(iNEXT)

# make sure you drop controls and zero-read samples if not already done
psx <- subset_samples(ps_fix, !Group %in% c("Negative control", "Positive control"))
psx <- prune_samples(sample_sums(psx) > 0, psx)

# orient OTU table as species x samples
mat <- as(otu_table(psx), "matrix")
if (!taxa_are_rows(psx)) mat <- t(mat)

# ensure numeric counts
mat <- round(mat, 0)
mode(mat) <- "numeric"

# build list of samples
comm_list <- lapply(seq_len(ncol(mat)), function(j) mat[, j][mat[, j] > 0])
# 1) get Location per sample from psx
loc <- as.data.frame(sample_data(psx))$Group
names(loc) <- rownames(sample_data(psx))

# 2) rename the curves to Location instead of sample IDs
names(comm_list) <- loc[colnames(mat)]

# then keep your existing:
out <- iNEXT(comm_list, q = c(0, 1, 2), datatype = "abundance")
ggiNEXT(out, type = 1)


################################################################################################################
library(vegan)
library(phyloseq)

# e.g. Bray-Curtis distances
dist <- phyloseq::distance(ps, method = "bray")
ord <- ordinate(ps, method = "PCoA", distance = dist)
meta <- data.frame(sample_data(ps_filt))
# plot by group
p_bray <- plot_ordination(ps, ord, color = "Group") + geom_point(size=4)
p_bray 
adonis_bray <- adonis2(dist ~ Group, data = meta, permutations = 999)
adonis_bray
# Jaccard (presence–absence) distance + PCoA
dist_jac <- phyloseq::distance(ps, method = "jaccard", binary = TRUE)
ord_jac  <- ordinate(ps, method = "PCoA", distance = dist_jac)

# Plot by Group
p_jac <- plot_ordination(ps, ord_jac, color = "Group") +
  geom_point(size = 4) +
  ggtitle("PCoA — Jaccard (presence–absence)")

p_jac

adonis_jac <- adonis2(dist_jac ~ Group, data = meta, permutations = 999)
adonis_jac

##============================================================================================
#### Shared vs unique taxa
##============================================================================================
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

## Optional venn / upset libs
suppressPackageStartupMessages({
  library(VennDiagram)
  library(ComplexUpset)   # modern alternative to UpSetR
})

#---------------#
# 1) Filter
#---------------#
ps_work <- subset_samples(
  ps_fix,
  !(Group %in% c("Negative Control","Negative control","Positive control","PC","NCDNA","NCPCR"))
)
ps_work <- prune_samples(sample_sums(ps_work) > 0, ps_work)

# Make sure Group is a factor (droplevels on factor, not character)
sample_data(ps_work)$Group <- factor(trimws(sample_data(ps_work)$Group))
grp <- droplevels(sample_data(ps_work)$Group)
stopifnot(nlevels(grp) == 2)   # the venn/upset below assumes 2 groups

#-----------------------------------------#
# 2) Collapse taxonomy (Species if present)
#-----------------------------------------#
tax_ranks <- rank_names(ps_work)
rank_to_use <- if ("Species" %in% tax_ranks) "Species" else if ("Genus" %in% tax_ranks) "Genus" else tail(tax_ranks, 1)

ps_tax <- tax_glom(ps_work, taxrank = rank_to_use, NArm = TRUE)
ps_tax <- prune_taxa(taxa_sums(ps_tax) > 0, ps_tax)

#-----------------------------------------#
# 3) Make taxa x group presence/absence
#-----------------------------------------#
# counts matrix (taxa x samples)
mat <- as(otu_table(ps_tax), "matrix")
if (!taxa_are_rows(ps_tax)) mat <- t(mat)

# Sum counts per group (works even if a group has 1 sample)
groups <- levels(grp)
mat_by_group <- sapply(groups, function(g) rowSums(mat[, grp == g, drop = FALSE]))
mode(mat_by_group) <- "numeric"

# Presence/absence by group
PA_by_group <- (mat_by_group > 0) * 1
rownames(PA_by_group) <- taxa_names(ps_tax)
colnames(PA_by_group) <- groups

#-----------------------------------------#
# 4) Quick summaries
#-----------------------------------------#
species_per_group <- colSums(PA_by_group)                  # richness per group
shared_n          <- sum(rowSums(PA_by_group) == ncol(PA_by_group))
unique_n_per_grp  <- colSums(PA_by_group == 1 & rowSums(PA_by_group) == 1)

species_per_group
shared_n
unique_n_per_grp

#-----------------------------------------#
# 5) Pairwise Venn (exactly 2 groups)
#-----------------------------------------#
if (ncol(PA_by_group) == 2) {
  set1 <- rownames(PA_by_group)[PA_by_group[,1] == 1]
  set2 <- rownames(PA_by_group)[PA_by_group[,2] == 1]
  inter_n <- length(intersect(set1, set2))
  
  grid.newpage()
  venn.plot <- draw.pairwise.venn(
    area1      = length(set1),
    area2      = length(set2),
    cross.area = inter_n,
    category   = colnames(PA_by_group),
    fill       = c("#E64B35", "#4DBBD5"),
    alpha      = 0.5,
    cex        = 1.4,
    cat.cex    = 1.3,
    cat.pos    = c(-20, 20),
    cat.dist   = c(0.04, 0.04)
  )
  png("venn_pairwise.png", width = 1800, height = 1400, res = 300)
  grid.newpage(); grid.draw(venn.plot); dev.off()
  
  pdf("venn_pairwise.pdf", width = 7, height = 6)
  grid.newpage(); grid.draw(venn.plot); dev.off()
}

#-----------------------------------------#
# 6) UpSet (robust—no hard-coded legend)
#-----------------------------------------#
up_df <- as.data.frame(PA_by_group)
up_df[] <- lapply(up_df, as.logical)

p_up <- upset(
  up_df,
  intersect = colnames(up_df)
) + labs(x = NULL)

ggsave("upset_groups.png", p_up, width = 10, height = 6, dpi = 300)
ggsave("upset_groups.pdf", p_up, width = 10, height = 6)

#-----------------------------------------#
# 7) Export shared/unique taxa table
#-----------------------------------------#
taxdf <- as.data.frame(tax_table(ps_tax))
taxdf$TaxonID <- rownames(taxdf)

shared_idx <- which(rowSums(PA_by_group) == ncol(PA_by_group))
uniq_idx   <- lapply(seq_len(ncol(PA_by_group)), function(j)
  which(PA_by_group[, j] == 1 & rowSums(PA_by_group) == 1)
)

# choose some tax columns present in your object
tax_cols <- intersect(c("Species","Genus","Family","Order","Class","Phylum","Kingdom"), colnames(taxdf))

shared_tbl <- if (length(shared_idx)) {
  cbind(taxdf[shared_idx, c("TaxonID", tax_cols), drop = FALSE], Where = "Shared")
} else NULL

unique_tbl <- do.call(rbind, lapply(seq_along(uniq_idx), function(j){
  if (length(uniq_idx[[j]]) == 0) return(NULL)
  cbind(taxdf[uniq_idx[[j]], c("TaxonID", tax_cols), drop = FALSE], Where = colnames(PA_by_group)[j])
}))

summary_tbl <- dplyr::bind_rows(shared_tbl, unique_tbl)
head(summary_tbl)
write.csv(summary_tbl, "taxa_shared_unique_by_group.csv", row.names = FALSE)


