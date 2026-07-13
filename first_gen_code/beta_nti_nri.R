## =========================
## 1) Libraries & setup
## =========================
library(microeco)
library(phyloseq)
library(ape)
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
sample_data(ps)$Group <- sample_data(ps)$Samples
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
group_col <- "Group"
stopifnot(group_col %in% colnames(dataset$sample_table))
dataset$sample_table[[group_col]] <- factor(dataset$sample_table[[group_col]])
groups <- levels(dataset$sample_table[[group_col]])

all_groups <- unique(dataset$sample_table[, group_col])
sesbeta_each <- list()
# calculate for each group, respectively
for(i in all_groups){
  # like the above operation, but need provide 'group' and 'select_group'
  test <- trans_nullmodel$new(dataset, group = group_col, select_group = i, filter_thres = 0.0005)
  test$cal_ses_betampd(runs = 1000, abundance.weighted = TRUE)
  sesbeta_each[[i]] <- test$res_ses_betampd
}
# merge and reshape to generate one symmetrical matrix
test <- lapply(sesbeta_each, reshape2::melt) %>% 
  do.call(rbind, .) %>%
  reshape2::dcast(., Var1~Var2, value.var = "value")
rownames(test) <- test[, 1]
test <- test[, -1, drop = FALSE]

common <- intersect(rownames(dataset$sample_table), rownames(test))
if (length(common) < 2) stop("Too few common samples between sample_table and betaNRI matrix.")

# subset both to the same samples (same order)
dataset$sample_table <- droplevels(dataset$sample_table[common, , drop = FALSE])
test <- test[common, common, drop = FALSE]
# like the above operation
dataset$beta_diversity[["betaNRI"]] <- test
t2 <- trans_beta$new(dataset = dataset, group = "Group", measure = "betaNRI")
t2$cal_group_distance()
# statistical analysis
t2$cal_group_distance_diff(method = "wilcox")
g1 <- t2$plot_group_distance(boxplot_add = "mean")
g1 + geom_hline(yintercept = -2, linetype = 2) + geom_hline(yintercept = 2, linetype = 2)
## =========================
## Style match to your NRI/NTI figures
## =========================
library(rstatix)
library(ggpubr)
library(ggbeeswarm)
df <- as.data.frame(g1$data)

# detect columns robustly
ycol   <- if ("value"   %in% names(df)) "value"   else if ("distance" %in% names(df)) "distance" else rlang::as_name(rlang::get_expr(g1$mapping$y))
grpcol <- if ("Group"   %in% names(df)) "Group"   else if ("group"    %in% names(df)) "group"    else "Group"

# enforce your original group order
df[[grpcol]] <- factor(df[[grpcol]], levels = levels(dataset$sample_table[["Group"]]))

# stats
kw  <- kruskal_test(df, reformulate(grpcol, response = ycol))
eff <- kruskal_effsize(df, reformulate(grpcol, response = ycol))  # eta^2[H]
pw  <- pairwise_wilcox_test(df, reformulate(grpcol, response = ycol), p.adjust.method = "BH") |>
  add_significance("p.adj") |>
  add_xy_position(x = grpcol, data = df)
pw_sig <- dplyr::filter(pw, p.adj <= 0.05)
bnri_plot_df <- df %>%
  group_by(Group) %>% slice_sample(n = 800) %>% ungroup()
# ggplot styled like your NRI/NTI
bnri_styled <- ggplot(bnri_plot_df, aes(x = .data[[grpcol]], y = .data[[ycol]], color = .data[[grpcol]])) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_quasirandom(groupOnX = TRUE, width = 0.15, size = 1.2, alpha = 0.6) +
  geom_hline(yintercept = -2, linetype = 2) +
  geom_hline(yintercept =  2, linetype = 2) +
  theme_bw(base_size = 12) +
  labs(
    title    = "",
    subtitle = paste0(
      "Kruskal–Wallis p = ", signif(kw$p, 3),
      " | eta^2[H] = ", round(eff$effsize, 3)
    ),
    x = "Group", y = expression(beta*"NRI")
  ) +
  # <- legend in ONE column
  guides(color = guide_legend(ncol = 1)) +
  # <- bold axes & tidy legend
  theme(
    axis.title.x = element_text(face = "bold", size = 15),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text.x  = element_text(face = "bold", size = 14),
    axis.text.y  = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold",size = 15),
    legend.text  = element_text(face = "bold",size = 13),
    legend.direction = "vertical",   # stacked
    legend.position  = "right"       # or "bottom" if you prefer
  )

if (nrow(pw_sig) > 0) {
  bnri_styled <- bnri_styled +
    ggpubr::stat_pvalue_manual(
      pw_sig,
      label = "p.adj.signif",
      tip.length = 0.01,
      hide.ns = TRUE
    )
}

print(bnri_styled)
# Save the plot as PNG
ggsave("bnri_styled.png", plot = bnri_styled, width = 8, height = 6, dpi = 300)
ggsave("bnri_styled.jpeg", plot = bnri_styled, width = 8, height = 6, dpi = 300)

# Or save as PDF
ggsave("bnri_styled.pdf", plot = bnri_styled, width = 8, height = 6)

##=======================================================================
#  2) - beta NTI
##=================================================================================
## =========================================================
## βNTI (betanti) — compute per group + styled plot
## =========================================================
suppressPackageStartupMessages({ library(picante) })

# use the same groups/order already in dataset$sample_table$Group
all_groups <- levels(dataset$sample_table[["Group"]])

# feature-detect microeco's βNTI function
.tmp <- trans_nullmodel$new(dataset, group = "Group", select_group = all_groups[1], filter_thres = 0.0005)
has_betamntd <- isTRUE(inherits(try(.tmp$cal_ses_betamntd, silent = TRUE), "function"))

sesbetanti_each <- list()

if (has_betamntd) {
  message("Using microeco::cal_ses_betamntd() for βNTI …")
  for (i in all_groups) {
    message("Group: ", i)
    tn <- trans_nullmodel$new(dataset, group = "Group", select_group = i, filter_thres = 0.0005)
    tn$cal_ses_betamntd(runs = 500, abundance.weighted = TRUE)
    sesbetanti_each[[i]] <- tn$res_ses_betamntd
  }
} else {
  message("Fallback to picante for βNTI …")
  # helper to subset ps by group (avoids NSE issues)
  ps_group_from_dataset <- function(ps, dataset, group_col, g) {
    sids <- rownames(dataset$sample_table[dataset$sample_table[[group_col]] == g, , drop = FALSE])
    phyloseq::prune_samples(sample_names(ps) %in% sids, ps)
  }
  for (i in all_groups) {
    message("Group: ", i)
    ps_g <- ps_group_from_dataset(ps, dataset, "Group", i)
    ps_g <- phyloseq::prune_taxa(taxa_sums(ps_g) > 0, ps_g)
    if (nsamples(ps_g) < 2) next
    
    comm <- as(phyloseq::otu_table(ps_g), "matrix")
    if (taxa_are_rows(ps_g)) comm <- t(comm)
    comm <- comm[, colSums(comm) > 0, drop = FALSE]
    
    phy  <- phyloseq::phy_tree(ps_g)
    cophen <- cophenetic(phy)
    
    # observed βMNTD
    bMNTD_obs <- picante::comdistnt(comm, cophen, abundance.weighted = TRUE)
    
    # null βMNTD with fixed margins
    RUNS <- 1000
    bMNTD_null <- replicate(RUNS, {
      comm_null <- vegan::r2dtable(1, rowSums(comm), colSums(comm))[[1]]
      picante::comdistnt(comm_null, cophen, abundance.weighted = TRUE)
    }, simplify = "array")
    
    null_mean <- apply(bMNTD_null, c(1,2), mean, na.rm = TRUE)
    null_sd   <- apply(bMNTD_null, c(1,2), sd,   na.rm = TRUE)
    bNTI_mat  <- (bMNTD_obs - null_mean) / null_sd
    diag(bNTI_mat) <- 0
    sesbetanti_each[[i]] <- bNTI_mat
  }
}

# merge to one symmetric matrix (like bNRI)
bnti_long <- lapply(sesbetanti_each, reshape2::melt) %>% do.call(rbind, .)
bnti_wide <- reshape2::dcast(bnti_long, Var1 ~ Var2, value.var = "value")
rownames(bnti_wide) <- bnti_wide[,1]
bnti_mat <- as.matrix(bnti_wide[,-1, drop = FALSE])
diag(bnti_mat) <- 0

# align to available samples (same as you did for bNRI)
common_bnti <- intersect(rownames(dataset$sample_table), rownames(bnti_mat))
stopifnot(length(common_bnti) >= 2)
dataset$sample_table <- droplevels(dataset$sample_table[common_bnti, , drop = FALSE])
bnti_mat <- bnti_mat[common_bnti, common_bnti, drop = FALSE]

# store & use microeco’s trans_beta to prepare group distances
dataset$beta_diversity[["betaNTI"]] <- bnti_mat
t_bnti <- trans_beta$new(dataset = dataset, group = "Group", measure = "betaNTI")
t_bnti$cal_group_distance()
t_bnti$cal_group_distance_diff(method = "wilcox")
g_bnti <- t_bnti$plot_group_distance(boxplot_add = "mean")

## ---------- Style like your NRI/NTI figure ----------
library(ggbeeswarm); library(rstatix); library(ggpubr)

df_bnti <- as.data.frame(g_bnti$data)
ycol_b  <- if ("value" %in% names(df_bnti)) "value" else if ("distance" %in% names(df_bnti)) "distance" else rlang::as_name(rlang::get_expr(g_bnti$mapping$y))
grpcol  <- if ("Group" %in% names(df_bnti)) "Group" else if ("group" %in% names(df_bnti)) "group" else "Group"
df_bnti[[grpcol]] <- factor(df_bnti[[grpcol]], levels = levels(dataset$sample_table[["Group"]]))

# stats
kw_bnti  <- kruskal_test(df_bnti, reformulate(grpcol, response = ycol_b))
eff_bnti <- kruskal_effsize(df_bnti, reformulate(grpcol, response = ycol_b))
pw_bnti  <- pairwise_wilcox_test(df_bnti, reformulate(grpcol, response = ycol_b), p.adjust.method = "BH") |>
  add_significance("p.adj") |>
  add_xy_position(x = grpcol, data = df_bnti)
pw_bnti_sig <- dplyr::filter(pw_bnti, p.adj <= 0.05)

# optional downsample points for speed/clarity
plot_df_bnti <- df_bnti %>% group_by(.data[[grpcol]]) %>% slice_sample(n = 800) %>% ungroup()

p_bnti <- ggplot(plot_df_bnti, aes(x = .data[[grpcol]], y = .data[[ycol_b]], color = .data[[grpcol]])) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_quasirandom(groupOnX = TRUE, width = 0.15, size = 1.2, alpha = 0.6) +
  geom_hline(yintercept = -2, linetype = 2) +
  geom_hline(yintercept =  2, linetype = 2) +
  theme_bw(base_size = 12) +
  labs(
    title    = expression(""),
    subtitle = paste0("Kruskal–Wallis p = ", signif(kw_bnti$p, 3),
                      " | eta^2[H] = ", round(eff_bnti$effsize, 3)),
    x = "Group", y = expression(beta*"NTI")
  ) +
  guides(color = guide_legend(ncol = 1)) +
  theme(
    axis.title.x = element_text(face = "bold", size = 15),
    axis.title.y = element_text(face = "bold", size = 15),
    axis.text.x  = element_text(face = "bold", size = 13),
    axis.text.y  = element_text(face = "bold", size = 13),
    legend.title = element_text(face = "bold",size = 15),
    legend.text  = element_text(size = 13),
    legend.direction = "vertical",
    legend.position  = "right"
  )

if (nrow(pw_bnti_sig) > 0) {
  p_bnti <- p_bnti +
    ggpubr::stat_pvalue_manual(
      pw_bnti_sig, label = "p.adj.signif",
      tip.length = 0.01, hide.ns = TRUE
    )
}

print(p_bnti)
# Save the plot as PNG
ggsave("p_bnti_styled.png", plot = p_bnti, width = 8, height = 6, dpi = 300)
ggsave("p_bnti_styled.jpeg", plot = p_bnti, width = 8, height = 6, dpi = 300)

# Or save as PDF
ggsave("p_bnti_styled.pdf", plot = p_bnti, width = 8, height = 6)

## =========================================================
## Spearman: βNRI / βNTI ~ year (facets = same groups as before)
## =========================================================
library(dplyr)
library(tidyr)
library(ggplot2)

# 1) metadata
meta_df <- as(sample_data(ps), "data.frame") %>%
  tibble::rownames_to_column("Sample")

# map year factor to numeric (like your NRI/NTI)
stopifnot("year" %in% names(meta_df))
meta_df <- meta_df %>%
  mutate(year_fac = factor(year, ordered = TRUE),
         year_num = as.numeric(year_fac))
## ------- build bnri_pairs / bnti_pairs from the stored matrices -------
stopifnot(!is.null(dataset$beta_diversity[["betaNRI"]]))
stopifnot(!is.null(dataset$beta_diversity[["betaNTI"]]))

make_pairs <- function(mat, st, value_name){
  # align to common samples & ensure matrix
  mat <- as.matrix(mat)
  common <- intersect(rownames(mat), rownames(st))
  mat <- mat[common, common, drop = FALSE]
  st  <- st[common, , drop = FALSE]
  
  # take upper triangle
  up <- upper.tri(mat)
  tibble::tibble(
    Sample1 = rownames(mat)[row(mat)[up]],
    Sample2 = colnames(mat)[col(mat)[up]],
    !!value_name := as.numeric(mat[up]),
    Group   = st[Sample1, "Group", drop = TRUE]
  )
}

bnri_pairs <- make_pairs(dataset$beta_diversity[["betaNRI"]], dataset$sample_table, "bNRI")
bnti_pairs <- make_pairs(dataset$beta_diversity[["betaNTI"]], dataset$sample_table, "bNTI")
## ----------------------------------------------------------------------

# 2) collapse pairwise β values to per-sample means (so we can join metadata)
bnri_sample <- bnri_pairs %>%
  pivot_longer(c(Sample1, Sample2), names_to = "Which", values_to = "Sample") %>%
  select(Sample, bNRI, Group) %>%
  group_by(Sample, Group) %>%
  summarise(bNRI = mean(bNRI, na.rm = TRUE), .groups="drop")

bnti_sample <- bnti_pairs %>%
  pivot_longer(c(Sample1, Sample2), names_to = "Which", values_to = "Sample") %>%
  select(Sample, bNTI, Group) %>%
  group_by(Sample, Group) %>%
  summarise(bNTI = mean(bNTI, na.rm = TRUE), .groups="drop")

# join metadata
df_beta <- full_join(bnri_sample, bnti_sample, by = c("Sample","Group")) %>%
  left_join(meta_df %>% select(Sample, Samples, year, year_num), by = "Sample")

# 3) long format
long_beta <- df_beta %>%
  pivot_longer(c(bNRI, bNTI), names_to = "Metric", values_to = "Score") %>%
  mutate(
    Dispersion = ifelse(Score >= 0, "Clustering", "Overdispersion"),
    Metric = factor(Metric, levels = c("bNRI","bNTI"))
  )

# restrict to same groups used before (Shoots, Roots, Soil, Seeds)
target_panels <- intersect(c("Shoots","Roots","Soil","Seeds"),
                           unique(long_beta$Samples))
long_sub <- long_beta %>%
  filter(Samples %in% target_panels,
         is.finite(Score), !is.na(year_num))

# 4) Spearman per facet
spear_df <- long_sub %>%
  group_by(Samples, Metric) %>%
  group_modify(~{
    x <- .x$year_num; y <- .x$Score
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    tibble(rho = unname(ct$estimate), p = ct$p.value, n = sum(complete.cases(x,y)))
  }) %>%
  ungroup() %>%
  mutate(label = sprintf("italic(R)==%.2f*','~~italic(p)==%.3g", rho, p))

# label positions
pos_df <- long_sub %>%
  group_by(Samples) %>%
  summarise(x = min(year_num, na.rm = TRUE),
            ymax = max(Score, na.rm = TRUE),
            rng = diff(range(Score, na.rm = TRUE))) %>%
  mutate(y1 = ymax - 0.05 * (rng+1e-8),
         y2 = ymax - 0.20 * (rng+1e-8))

spear_df <- spear_df %>%
  left_join(pos_df, by = "Samples") %>%
  mutate(y = ifelse(Metric == "bNRI", y1, y2))

# 5) plot
cols <- c(bNRI = "#7B61FF", bNTI = "#00A6A6")
shps <- c(Clustering = 16, Overdispersion = 17)

p_corr_beta <- ggplot(long_sub, aes(x = year_num, y = Score, color = Metric)) +
  geom_point(aes(shape = Dispersion), alpha = 0.75, size = 2) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1) +
  facet_wrap(~ Samples, ncol = 2, scales = "free_y") +
  scale_color_manual(values = cols) +
  scale_shape_manual(values = shps) +
  labs(x = "Year (1 = First, 2 = Second)",
       y = "Phylogenetic beta diversity (βNRI / βNTI)",
       color = NULL, shape = NULL,
       title = "") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right") +
  coord_cartesian(clip = "off") +
  expand_limits(y = max(spear_df$y, na.rm = TRUE) + 0.05)

p_corr_beta <- p_corr_beta +
  geom_text(data = spear_df,
            aes(x = x, y = y, label = label, color = Metric),
            parse = TRUE, hjust = 0, vjust = 1, size = 3.5, show.legend = FALSE)

print(p_corr_beta)

ggsave("p_corr_beta.png", plot = p_corr_beta, width = 8, height = 6, dpi = 300)
ggsave("p_corr_beta.jpeg", plot = p_corr_beta, width = 8, height = 6, dpi = 300)

# Or save as PDF
ggsave("p_corr_beta.pdf", plot = p_corr_beta, width = 8, height = 6)

#############################
