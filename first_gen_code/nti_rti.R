## =========================
## 1) Libraries & setup
## =========================
library(microeco)
library(ape)
library(phyloseq)
library(vegan)
library(tidyverse)
library(glue)
library(ggrepel)
library(RColorBrewer)
library(file2meco)
library(purrr)
library(reshape2)
library(ggpubr)
library(rstatix)

setwd("/home/bio/Genomics/dada2_github/salma_data_harmala")
list.files()

## =========================
## 2) Load phyloseq & attach IQ-TREE tree
## =========================
ps <- readRDS("phyloseq_obj_Salma-all.rds")
phy_tree(ps) <- read.tree("iqtree_all_data.treefile")
head(sample_data(ps))
mt <- phyloseq2meco(ps)

# mt from your previous line: mt <- phyloseq2meco(ps)
dataset <- if (inherits(mt, "microtable")) mt else mt$microtable
dataset$tidy_dataset()

# sanity: need a phylogenetic tree for NRI/NTI
if (is.null(dataset$phylo_tree)) {
  stop("Phylogenetic tree is required in mt$phylo_tree for NRI/NTI.")
}

# group by 'Samples' as requested
group_col <- "Samples"
stopifnot(group_col %in% colnames(dataset$sample_table))
dataset$sample_table[[group_col]] <- factor(dataset$sample_table[[group_col]])
groups <- levels(dataset$sample_table[[group_col]])

set.seed(123)  # reproducibility for null-model randomizations

nri_nti_list <- map(groups, function(g) {
  tn <- trans_nullmodel$new(
    dataset,
    group = group_col,
    select_group = g,
    filter_thres = 0.0005
  )
  # Alpha metrics (per sample)
  tn$cal_NRI(null.model = "taxa.labels", abundance.weighted = TRUE, runs = 500)
  tn$cal_NTI(null.model = "taxa.labels", abundance.weighted = TRUE, runs = 500)
  
  out <- tn$res_NRI[, c("NRI"), drop = FALSE] %>%
    rownames_to_column("Sample") %>%
    left_join(
      tn$res_NTI[, c("NTI"), drop = FALSE] %>% rownames_to_column("Sample"),
      by = "Sample"
    )
  out$Group <- g
  out
})

# ---- PRINT: per-sample NRI/NTI table ----
nri_nti_by_sample <- bind_rows(nri_nti_list) %>% relocate(Group, Sample)
print(nri_nti_by_sample)

# ---- PRINT: per-group summary (mean ± sd) ----
nri_nti_summary <- nri_nti_by_sample %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    NRI_mean = mean(NRI, na.rm = TRUE),
    NRI_sd   = sd(NRI,   na.rm = TRUE),
    NTI_mean = mean(NTI, na.rm = TRUE),
    NTI_sd   = sd(NTI,   na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(Group)
print(nri_nti_summary)

## ================================================================================================================================
## Boxplots + significance (KW + pairwise Wilcoxon with stars)
## ==============================================================================================================================
library(ggpubr)
library(rstatix)

stopifnot(all(c("Group","NRI","NTI") %in% colnames(nri_nti_by_sample)))
n_groups <- nlevels(factor(nri_nti_by_sample$Group))

if (n_groups >= 2) {
  ## -------- NRI stats --------
  kw_nri  <- nri_nti_by_sample %>% kruskal_test(NRI ~ Group)
  eff_nri <- nri_nti_by_sample %>% kruskal_effsize(NRI ~ Group)  # eta^2[H]
  pw_nri  <- nri_nti_by_sample %>%
    pairwise_wilcox_test(NRI ~ Group, p.adjust.method = "BH") %>%
    add_significance("p.adj") %>%
    add_xy_position(x = "Group", data = nri_nti_by_sample)
  pw_nri_sig <- pw_nri %>% dplyr::filter(p.adj <= 0.05)
  
  ## -------- NTI stats --------
  kw_nti  <- nri_nti_by_sample %>% kruskal_test(NTI ~ Group)
  eff_nti <- nri_nti_by_sample %>% kruskal_effsize(NTI ~ Group)
  pw_nti  <- nri_nti_by_sample %>%
    pairwise_wilcox_test(NTI ~ Group, p.adjust.method = "BH") %>%
    add_significance("p.adj") %>%
    add_xy_position(x = "Group", data = nri_nti_by_sample)
  pw_nti_sig <- pw_nti %>% dplyr::filter(p.adj <= 0.05)
  
  ## -------- NRI plot with stars --------
  p_nri <- ggplot(nri_nti_by_sample, aes(x = Group, y = NRI, color = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.7, size = 1.8) +
    geom_hline(yintercept = -2, linetype = 2) +
    geom_hline(yintercept =  2, linetype = 2) +
    theme_bw(base_size = 12) +
    labs(
      title    = "NRI by group (Samples)",
      subtitle = paste0(
        "Kruskal–Wallis: p = ", signif(kw_nri$p, 3),
        " | effect size (eta^2[H]) = ", round(eff_nri$effsize, 3)
      ),
      x = "Samples", y = "NRI"
    ) +
    guides(color = guide_legend(ncol = 2))
  
  if (nrow(pw_nri_sig) > 0) {
    p_nri <- p_nri +
      stat_pvalue_manual(
        pw_nri_sig,
        label = "p.adj.signif",    # *** ** *  ns
        tip.length = 0.01,
        hide.ns = TRUE
      )
  }
  
  ## -------- NTI plot with stars --------
  p_nti <- ggplot(nri_nti_by_sample, aes(x = Group, y = NTI, color = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.7, size = 1.8) +
    geom_hline(yintercept = -2, linetype = 2) +
    geom_hline(yintercept =  2, linetype = 2) +
    theme_bw(base_size = 12) +
    labs(
      title    = "NTI by group (Samples)",
      subtitle = paste0(
        "Kruskal–Wallis: p = ", signif(kw_nti$p, 3),
        " | effect size (eta^2[H]) = ", round(eff_nti$effsize, 3)
      ),
      x = "Samples", y = "NTI"
    ) +
    guides(color = guide_legend(ncol = 2))
  
  if (nrow(pw_nti_sig) > 0) {
    p_nti <- p_nti +
      stat_pvalue_manual(
        pw_nti_sig,
        label = "p.adj.signif",
        tip.length = 0.01,
        hide.ns = TRUE
      )
  }
  
  print(p_nri)
  print(p_nti)
  
  ## Also print full stats to console
  cat("\nKruskal–Wallis (NRI):\n"); print(kw_nri)
  cat("\nEffect size (NRI, eta^2[H]):\n"); print(eff_nri)
  cat("\nPairwise Wilcoxon BH (NRI):\n"); print(pw_nri %>% select(group1, group2, p, p.adj, p.adj.signif))
  
  cat("\nKruskal–Wallis (NTI):\n"); print(kw_nti)
  cat("\nEffect size (NTI, eta^2[H]):\n"); print(eff_nti)
  cat("\nPairwise Wilcoxon BH (NTI):\n"); print(pw_nti %>% select(group1, group2, p, p.adj, p.adj.signif))
  
} else {
  message("Only one level in 'Samples' — KW and pairwise tests skipped. Showing plain boxplots.")
  
  p_nri <- ggplot(nri_nti_by_sample, aes(x = Group, y = NRI, color = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.7, size = 1.8) +
    theme_bw(base_size = 12) +
    labs(title = "NRI by group (Samples)", x = "Samples", y = "NRI")
  
  p_nti <- ggplot(nri_nti_by_sample, aes(x = Group, y = NTI, color = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.7, size = 1.8) +
    theme_bw(base_size = 12) +
    labs(title = "NTI by group (Samples)", x = "Samples", y = "NTI")
  
  print(p_nri); print(p_nti)
}

## =========================
## Spearman: NRI/NTI ~ year (facets: Rhizosphere, Roots)
## =========================
library(dplyr)
library(tidyr)
library(ggplot2)

# 1) bring in metadata (year, Samples)
meta_df <- as(sample_data(ps), "data.frame") %>%
  tibble::rownames_to_column("Sample")

# map year (factor/strings) -> ordered numeric for Spearman
# e.g., "First year" -> 1, "Second year" -> 2
if (!"year" %in% names(meta_df)) stop("Column 'year' not found in sample metadata.")
meta_df <- meta_df %>%
  mutate(year_fac = factor(year, ordered = TRUE),
         year_num = as.numeric(year_fac))

# 2) join NRI/NTI with metadata
df <- nri_nti_by_sample %>%
  left_join(meta_df %>% select(Sample, Samples, year, year_num), by = "Sample")

# 3) long format to plot both metrics together
long <- df %>%
  pivot_longer(c(NRI, NTI), names_to = "Metric", values_to = "Score") %>%
  mutate(
    # for shapes like the example (clustering vs overdispersion)
    Dispersion = ifelse(Score >= 0, "Clustering", "Overdispersion"),
    Metric = factor(Metric, levels = c("NRI","NTI"))
  )

target_panels <- intersect(c("Shoots","Roots","Soil","Seeds"), unique(long$Samples))
long_sub <- long %>% filter(Samples %in% target_panels,
                            is.finite(Score), !is.na(year_num))

# 2) Spearman per facet x metric, build plotmath-safe label
spear_df <- long_sub %>%
  dplyr::group_by(Samples, Metric) %>%
  dplyr::group_modify(~{
    x <- .x$year_num; y <- .x$Score
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    tibble(rho = unname(ct$estimate), p = ct$p.value, n = sum(stats::complete.cases(x,y)))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    # NOTE the comma: *','~~  (this avoids the parse error)
    label = sprintf("italic(R)==%.2f*','~~italic(p)==%.3g", rho, p)
  )

# 3) label positions
pos_df <- long_sub %>%
  dplyr::group_by(Samples) %>%
  dplyr::summarise(x = min(year_num, na.rm = TRUE),
                   ymax = max(Score, na.rm = TRUE),
                   rng = diff(range(Score, na.rm = TRUE))) %>%
  dplyr::mutate(y1 = ymax - 0.05 * (rng + 1e-8),   # NRI line
                y2 = ymax - 0.20 * (rng + 1e-8))   # NTI line

spear_df <- spear_df %>%
  dplyr::left_join(pos_df, by = "Samples") %>%
  dplyr::mutate(y = ifelse(Metric == "NRI", y1, y2))

# 4) plot
cols <- c(NRI = "#7B61FF", NTI = "#00A6A6")
shps <- c(Clustering = 16, Overdispersion = 17)

p_corr <- ggplot(long_sub, aes(x = year_num, y = Score, color = Metric)) +
  geom_point(aes(shape = Dispersion), alpha = 0.75, size = 2) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1) +
  facet_wrap(~ Samples, ncol = 2, scales = "free_y") +
  scale_color_manual(values = cols) +
  scale_shape_manual(values = shps) +
  labs(x = "Year (1 = First, 2 = Second)",
       y = "Phylogenetic alpha diversity (NRI / NTI)",
       color = NULL, shape = NULL,
       title = "Spearman correlations between NRI/NTI and Year",
       subtitle = "Faceted by compartment") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right") +
  # keep labels visible even if beyond current y-range
  coord_cartesian(clip = "off") +
  expand_limits(y = max(spear_df$y, na.rm = TRUE) + 0.05)

p_corr <- p_corr +
  geom_text(data = spear_df,
            aes(x = x, y = y, label = label, color = Metric),
            parse = TRUE, hjust = 0, vjust = 1, size = 3.5, show.legend = FALSE)

print(p_corr)
