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
ps <- base::readRDS("phyloseq_obj_mammal.rds")
result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
res1path <- paste(result_path,"/Base_diversity_16s",sep = "")
fs::dir_create(res1path)

list.files()
group <- "Campaign"
sample_data(ps)$Group <- sample_data(ps)[[group]]
sample_data(ps)$Group <- trimws(sample_data(ps)$Group)
phyloseq::sample_data(ps)$Group %>%unique()

sample_sums(ps)
#otu_table(physeq_obj)
# Remove controls
ps_filt <- subset_samples(ps, !(Group %in% c("Negative Control", "Negative control", "Positive control")))
sample_sums(ps_filt)
# Remove low-depth samples
ps_filt <- prune_samples(sample_sums(ps_filt) >= 100, ps_filt)
table(sample_data(ps_filt)$Group)
# assumes ps_filt is already controls-removed + depth-pruned
# 0) Prep
sdat <- as.data.frame(sample_data(ps_filt))
grp  <- factor(sdat$Group)   # <-- fixes the droplevels() error

# 1) Number of reads per group
reads_by_group   <- tapply(sample_sums(ps_filt), grp, sum, na.rm = TRUE)
reads_by_group
# (extras)
reads_mean_group <- tapply(sample_sums(ps_filt), grp, mean, na.rm = TRUE)
reads_n_samples  <- table(grp)

# 2) Number of ASVs present in each group (≥1 read in any sample of that group)
otu <- as(otu_table(ps_filt), "matrix")
if (!taxa_are_rows(ps_filt)) otu <- t(otu)
idx_by_group <- split(seq_len(ncol(otu)), grp)

asvs_by_group <- sapply(idx_by_group, function(cols) {
  sub <- otu[, cols, drop = FALSE]
  sum(rowSums(sub) > 0)
})
asvs_by_group


# 1) Alpha metrics per sample
alpha_tbl <- estimate_richness(ps_filt, measures = c("Observed","Shannon","Simpson")) %>%
  tibble::rownames_to_column("SampleID")

# 2) Attach Group from sample_data
meta_tbl <- data.frame(sample_data(ps_filt)) %>%
  tibble::rownames_to_column("SampleID") %>%
  dplyr::select(SampleID, Group)

alpha_tbl <- alpha_tbl %>%
  left_join(meta_tbl, by = "SampleID") %>%
  mutate(Group = droplevels(factor(Group)))
# How many samples per group (after your filtering)
table(alpha_tbl$Group)

# Peek at the first rows
head(alpha_tbl)
# Wilcoxon tests for each metric (Akagera NP vs Mara River)
wilcox_observed <- wilcox.test(Observed ~ Group, data = alpha_tbl, exact = FALSE)
wilcox_shannon  <- wilcox.test(Shannon  ~ Group, data = alpha_tbl, exact = FALSE)
wilcox_simpson  <- wilcox.test(Simpson  ~ Group, data = alpha_tbl, exact = FALSE)

wilcox_observed$p.value
wilcox_shannon$p.value
wilcox_simpson$p.value

# Long format for faceted plotting
alpha_long <- alpha_tbl %>%
  pivot_longer(cols = c(Observed, Shannon, Simpson),
               names_to = "Metric", values_to = "Value")

# Optional: define the order of metrics in facets
alpha_long$Metric <- factor(alpha_long$Metric, levels = c("Observed","Shannon","Simpson"))

# Single comparison (two groups)
pair <- list(c("Akagera NP","Mara River"))

p_alpha <- ggplot(alpha_long, aes(x = Group, y = Value)) +
  geom_violin(trim = FALSE, alpha = 0.2) +
  geom_boxplot(width = 0.18, outlier.shape = NA) +
  geom_jitter(width = 0.08, height = 0, size = 2, alpha = 0.7) +
  facet_wrap(~ Metric, scales = "free_y") +
  ggpubr::stat_compare_means(comparisons = pair, method = "wilcox.test",
                             label = "p.format", hide.ns = TRUE) +
  labs(x = NULL, y = "Alpha diversity", title = "Alpha diversity by group") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        axis.text.x = element_text(angle = 15, hjust = 1))

p_alpha
# Save if you like:
ggsave("12s_camp-alpha_diversity_by_group.png", p_alpha, width = 9, height = 5, dpi = 300)




##====================================================================================
#### beta 
##====================================================================================
library(vegan)
library(phyloseq)
meta <- data.frame(sample_data(ps_filt))
# e.g. Bray-Curtis distances
dist <- phyloseq::distance(ps_filt, method = "bray")
ord <- ordinate(ps_filt, method = "PCoA", distance = dist)

# plot by group
p_bray <-plot_ordination(ps_filt, ord, color = "Group") + geom_point(size=4)
p_bray
adonis_bray <- adonis2(dist ~ Group, data = meta, permutations = 999)
adonis_bray
# Jaccard (presence–absence) distance + PCoA
dist_jac <- phyloseq::distance(ps_filt, method = "jaccard", binary = TRUE)
ord_jac  <- ordinate(ps_filt, method = "PCoA", distance = dist_jac)

# Plot by Group
p_jac <- plot_ordination(ps_filt, ord_jac, color = "Group") +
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
library(VennDiagram)
library(UpSetR)
library(grid)   # for Venn drawing

# If needed, drop controls already here
ps_work <- subset_samples(
  ps_filt,
  !(Group %in% c("Negative Control","Negative control","Positive control","PC","NCDNA","NCPCR"))
)
ps_work <- prune_samples(sample_sums(ps_work) > 0, ps_work)

# Collapse to Species level (if your prof wants species)
ps_species <- tax_glom(ps_work, taxrank = "Species")
ps_species <- prune_taxa(taxa_sums(ps_species) > 0, ps_species)

# Extract count matrix (taxa x samples)
otu <- as(otu_table(ps_species), "matrix")
if (!taxa_are_rows(ps_species)) otu <- t(otu)

# Group factor for samples
grp <- droplevels(factor(sample_data(ps_species)$Group))
groups <- levels(grp)

# Build a taxa x group matrix by summing counts across samples of each group
# then convert to presence/absence (1/0) via rowSums > 0
PA_by_group <- sapply(groups, function(g) {
  cols <- which(grp == g)
  as.integer(rowSums(otu[, cols, drop = FALSE]) > 0)
})
rownames(PA_by_group) <- rownames(otu)

# Quick summaries
species_per_group <- colSums(PA_by_group)           # how many species in each group
shared_n          <- sum(rowSums(PA_by_group) == ncol(PA_by_group))
unique_n_per_grp  <- colSums(PA_by_group == 1 & rowSums(PA_by_group) == 1)

species_per_group
shared_n
unique_n_per_grp

stopifnot(ncol(PA_by_group) == 2)  # ensure 2 groups for pairwise Venn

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
grid.newpage(); grid.draw(venn.plot)
dev.off()

pdf("venn_pairwise.pdf", width = 7, height = 6)
grid.newpage(); grid.draw(venn.plot)
dev.off()

##################
library(ComplexUpset)
library(ggplot2)

# data
up_df <- as.data.frame(PA_by_group)
up_df[] <- lapply(up_df, as.logical)

# automatically use all set names
sets <- colnames(up_df)

# upset plot with automatic set names
p <- upset(
  up_df,
  intersect = sets
) +
  # relabel legend: first col, shared, second col
  scale_fill_manual(
    name   = NULL,
    breaks = c("1","1-2","2"),
    values = c("1"="#E64B35", "1-2"="#00A087", "2"="#4DBBD5")
  ) +
  labs(x = NULL) +
  theme(legend.position = "right")

# save outputs
ggsave("upset_colored_auto.png", p, width = 10, height = 6, dpi = 300)
ggsave("upset_colored_auto.pdf", p, width = 10, height = 6)

##################################
# UpSetR expects a data.frame of 0/1 columns per set
up_df <- as.data.frame(PA_by_group)
upset(up_df, nsets = ncol(up_df), order.by = "freq")

taxdf <- tax_table(ps_species) %>% as.data.frame()
taxdf$TaxonID <- rownames(taxdf)

present_in <- function(idx) colnames(PA_by_group)[which(PA_by_group[idx, ] == 1)]
shared_idx <- which(rowSums(PA_by_group) == ncol(PA_by_group))
uniq_idx   <- lapply(seq_len(ncol(PA_by_group)), function(j)
  which(PA_by_group[, j] == 1 & rowSums(PA_by_group) == 1))

shared_tbl <- taxdf[shared_idx, c("TaxonID","Species","Genus","Family")]
shared_tbl$Where <- "Shared"

unique_tbl <- do.call(rbind, lapply(seq_along(uniq_idx), function(j){
  if(length(uniq_idx[[j]]) == 0) return(NULL)
  out <- taxdf[uniq_idx[[j]], c("TaxonID","Species","Genus","Family")]
  out$Where <- colnames(PA_by_group)[j]
  out
}))

summary_tbl <- bind_rows(shared_tbl, unique_tbl)
head(summary_tbl)
write.csv(summary_tbl, "species_shared_unique_by_group.csv", row.names = FALSE)


library(betapart)
pa <- decostand(t(otu), "pa")  # presence–absence
beta <- beta.pair(pa, index.family="jaccard")
beta
library(dplyr)

# Make full dissimilarity matrices
jac <- as.matrix(beta$beta.jac)
jtu <- as.matrix(beta$beta.jtu)
jne <- as.matrix(beta$beta.jne)

# Metadata: which sample belongs to which Group
meta <- data.frame(sample_data(ps_filt))
groups <- meta$Group
names(groups) <- rownames(meta)

# Function to compute mean dissimilarity within/between groups
group_mean <- function(mat, groups) {
  rn <- rownames(mat)
  cn <- colnames(mat)
  out <- expand.grid(i = rn, j = cn, stringsAsFactors = FALSE) %>%
    # keep only upper triangle (avoid i==j and duplicates)
    filter(match(i, rn) < match(j, cn)) %>%
    mutate(
      g1 = groups[i],
      g2 = groups[j],
      type = ifelse(g1 == g2, "Within", "Between"),
      val = mapply(function(a, b) mat[a, b], i, j)
    )
  out %>%
    group_by(type) %>%
    summarise(mean_val = mean(val, na.rm = TRUE), .groups = "drop")
}


group_mean(jac, groups)  # total Jaccard
group_mean(jtu, groups)  # turnover
group_mean(jne, groups)  # nestedness

df_jac <- group_mean(jac, groups)
df_jtu <- group_mean(jtu, groups)
df_jne <- group_mean(jne, groups)

df_all <- bind_rows(
  mutate(df_jac, metric="Jaccard"),
  mutate(df_jtu, metric="Turnover"),
  mutate(df_jne, metric="Nestedness")
)

ggplot(df_all, aes(x=type, y=mean_val, fill=metric)) +
  geom_col(position="dodge") +
  labs(y="Mean dissimilarity", x=NULL, title="Beta diversity partitioning") +
  theme_bw()

library(pheatmap)
pheatmap(jac, cluster_rows=TRUE, cluster_cols=TRUE,
         main="Pairwise Jaccard dissimilarity")

library(dplyr)

# Function to compute mean dissimilarity between groups
group_dist <- function(mat, groups) {
  df <- expand.grid(i = rownames(mat), j = colnames(mat), stringsAsFactors = FALSE) %>%
    filter(i < j) %>%
    mutate(
      g1 = groups[i],
      g2 = groups[j],
      val = mapply(function(a,b) mat[a,b], i, j)
    )
  df %>%
    group_by(g1, g2) %>%
    summarise(mean_val = mean(val, na.rm = TRUE), .groups="drop")
}

# Run for Jaccard, Turnover, Nestedness
jac_grp <- group_dist(jac, groups) %>% mutate(metric="Jaccard")
jtu_grp <- group_dist(jtu, groups) %>% mutate(metric="Turnover")
jne_grp <- group_dist(jne, groups) %>% mutate(metric="Nestedness")

df_grp <- bind_rows(jac_grp, jtu_grp, jne_grp)

ggplot(df_grp, aes(x=g1, y=g2, fill=mean_val)) +
  geom_tile(color="white") +
  geom_text(aes(label=round(mean_val,2))) +
  facet_wrap(~metric) +
  scale_fill_gradient(low="white", high="red") +
  labs(title="Group-level beta diversity (Akagera vs Mara)",
       fill="Mean dissimilarity") +
  theme_bw()

