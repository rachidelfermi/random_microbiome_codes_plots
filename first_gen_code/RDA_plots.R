## =========================
## 1) Libraries & setup
## =========================
library(ape)         # read.tree
library(phyloseq)    # UniFrac + phyloseq glue
library(vegan)       # capscale, anova, varpart, vif.cca
library(tidyverse)   # dplyr, ggplot2
library(glue)
library(ggrepel)
library(RColorBrewer)

setwd("/home/bio/Genomics/dada2_github/salma_data_harmala")

list.files()
## =========================
## 2) Load phyloseq & attach IQ-TREE tree
## =========================
ps <- readRDS("phyloseq_obj_Salma-soil.rds")

# Attach the ML tree produced by IQ-TREE v3
tree_ml <- read.tree("iqtree_all_data.treefile")
phy_tree(ps) <- tree_ml

# Harmonize taxa between table and tree (intersection only)
tip.keep <- intersect(taxa_names(ps), phy_tree(ps)$tip.label)
ps <- prune_taxa(tip.keep, ps)

# Optional: drop samples with all-zero counts (if any)
ps <- prune_samples(sample_sums(ps) > 0, ps)
sample_data(ps)$Group <- NULL
head(sample_data(ps))
## =========================
## 3) UniFrac distances (pick one)
## =========================
# Unweighted UniFrac (presence/absence)
malva.uni <- UniFrac(ps, weighted = FALSE, normalized = TRUE)

# Weighted UniFrac (abundance-weighted), if preferred:
# malva.uni <- UniFrac(ps, weighted = TRUE, normalized = TRUE)

## =========================
## 4) Metadata & predictors for CAP
## =========================
meta_df <- as(sample_data(ps), "data.frame")

# Choose your predictors present in meta_df (edit if needed)
pred_vars <- c("pH", "K2O", "Total_N")
missing <- setdiff(pred_vars, colnames(meta_df))
if (length(missing)) {
  stop(glue("These predictors are missing in metadata: {toString(missing)}"))
}

# Keep only rows that appear in the distance object (should already match)
meta_df <- meta_df[match(labels(malva.uni), rownames(meta_df)), , drop = FALSE]

## =========================
## 5) CAP (distance-based RDA on UniFrac)
## =========================
# IMPORTANT: when response is a 'dist' object, do NOT set distance="euclidean".
# 'add = TRUE' is recommended for non-Euclidean distances to make them Euclidean.
form_cap <- as.formula(glue("malva.uni ~ {paste(pred_vars, collapse = ' + ')}"))

cap_result_refined <- capscale(form_cap, data = meta_df, add = TRUE, na.action = na.omit)

# Model tests
anova_overall  <- anova(cap_result_refined)                                   # overall test
anova_marginal <- anova(cap_result_refined, by = "margin", permutations = 999) # each term
vifs           <- vif.cca(cap_result_refined)                                  # multicollinearity

print(anova_overall)
print(anova_marginal)
print(vifs)

## =========================
## 6) Extract scores & variance explained
## =========================
eig_vals <- cap_result_refined$CCA$eig
percent_explained <- eig_vals / sum(cap_result_refined$tot.chi) * 100
pretty_pe <- format(round(percent_explained[1:2], 1), nsmall = 1)

# Site (sample) scores
site_scores <- scores(cap_result_refined, display = "sites") %>% as.data.frame()
site_scores$Group <- rownames(site_scores)
colnames(site_scores)[1:2] <- c("CAP1", "CAP2")
head(site_scores)
head(meta_df)
# Merge plotting metadata (use meta_df; if you have a different table, replace here)
cap_data <- site_scores %>% 
  dplyr::left_join(meta_df %>% rownames_to_column("Group"), by = "Group")

# Biplot arrows for constrained variables
env_arrows <- scores(cap_result_refined, display = "bp") %>% as.data.frame()
env_arrows$Variable <- rownames(env_arrows)
env_arrows <- env_arrows %>% dplyr::filter(Variable %in% pred_vars)

# R^2 and adjusted R^2
r2_results  <- RsquareAdj(cap_result_refined)
r2_text     <- glue("R² = {format(round(r2_results$r.squared, 3), nsmall = 3)}")
adj_r2_text <- glue("Adj. R² = {format(round(r2_results$adj.r.squared, 3), nsmall = 3)}")

# p-value from overall ANOVA
p_overall <- anova_overall$`Pr(>F)`[1]

## =========================
## 7) Plot CAP
## =========================
# Color palette; expects a column 'Sites' (change if you use a different grouping)
# my_colors <- c(brewer.pal(n = 12, name = "Paired"), "magenta4")
# 
# # If 'Sites' is absent, create a dummy grouping by sample ID to avoid errors
# if (!"Sites" %in% colnames(cap_data)) {
#   cap_data$Sites <- cap_data$Group
# }
# 
# cap_plot <- cap_data %>%
#   ggplot(aes(x = CAP1, y = CAP2)) +
#   geom_point(aes(color = Sites), size = 3, alpha = 0.95) +
#   geom_segment(data = env_arrows,
#                aes(x = 0, y = 0, xend = CAP1, yend = CAP2),
#                arrow = arrow(length = unit(0.3, "cm")),
#                color = "black", linewidth = 0.6) +
#   geom_text_repel(data = env_arrows,
#                   aes(x = CAP1, y = CAP2, label = Variable),
#                   size = 4, color = "black", max.overlaps = Inf) +
#   theme_bw(base_size = 12) +
#   scale_color_manual(values = my_colors) +
#   labs(
#     x = glue("CAP1 [{pretty_pe[1]}%]"),
#     y = glue("CAP2 [{pretty_pe[2]}%]"),
#     color = "Sites",
#     title = glue("{adj_r2_text}; p = {format(p_overall, digits = 3)}")
#   ) +
#   theme(
#     legend.background = element_rect(fill = "lightblue", colour = "black", linewidth = 0.5)
#   )
# 
# print(cap_plot)
##########"
# Choose a grouping variable that has few levels:
group_var <- "year"     # or "year" or "Samples" (adjust to your data)

# Build a factor for plotting
cap_data$GroupVar <- factor(cap_data[[group_var]])

# Dynamic palette sized to the number of groups
n_groups <- nlevels(cap_data$GroupVar)
pal <- scales::hue_pal()(n_groups)  # built-in, no extra packages
names(pal) <- levels(cap_data$GroupVar)

cap_plot <- cap_data %>%
  ggplot(aes(x = CAP1, y = CAP2)) +
  geom_point(aes(color = GroupVar), size = 3, alpha = 0.95) +
  geom_segment(data = env_arrows,
               aes(x = 0, y = 0, xend = CAP1, yend = CAP2),
               arrow = arrow(length = unit(0.3, "cm")),
               color = "black", linewidth = 0.6) +
  geom_text_repel(data = env_arrows,
                  aes(x = CAP1, y = CAP2, label = Variable),
                  size = 4, color = "black", max.overlaps = Inf) +
  theme_bw(base_size = 12) +
  scale_color_manual(values = pal, name = group_var) +
  labs(
    x = glue("CAP1 [{pretty_pe[1]}%]"),
    y = glue("CAP2 [{pretty_pe[2]}%]"),
    title = glue("{adj_r2_text}; p = {format(p_overall, digits = 3)}")
  ) +
  guides(color = guide_legend(ncol = 3)) +
  theme(legend.background = element_rect(fill = "lightblue", colour = "black", linewidth = 0.5))

print(cap_plot)
############"


## =========================
## 9) Optional: save outputs
## =========================
# ggsave("cap_plot_unifrac.png", cap_plot, width = 7, height = 5, dpi = 300)
# saveRDS(list(cap = cap_result_refined,
#              anova_overall = anova_overall,
#              anova_marginal = anova_marginal,
#              vifs = vifs,
#              unifrac = malva.uni),
#         file = "cap_unifrac_results.rds")
#""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""
###########################################################################################
###### venn diagram variation partition
###########################################################################################

# helper (keep if not already defined)
select_if_present <- function(df, vars) {
  keep <- intersect(vars, colnames(df))
  if (!length(keep)) stop(paste("None of", toString(vars), "found in metadata"))
  out <- df[, keep, drop = FALSE]
  chr_cols <- vapply(out, is.character, logical(1))
  if (any(chr_cols)) out[chr_cols] <- lapply(out[chr_cols], factor)
  out
}
head(sample_data(ps))
# --- Define sets ---
Edaphic <- select_if_present(meta_df, c("EC","Total_N","Cu","pH","OM"))
Year    <- select_if_present(meta_df, c("year"))       # factor with ≥2 levels
Climate <- select_if_present(meta_df, c("Humidity"))   # numeric

# (Optional) standardize edaphic numerics for stability
num_cols <- vapply(Edaphic, is.numeric, logical(1))
Edaphic[, num_cols] <- scale(Edaphic[, num_cols, drop = FALSE])

# Complete cases across numeric predictors
cc_mat <- cbind(Edaphic[, num_cols, drop = FALSE], Climate)
keep_rows <- complete.cases(cc_mat)

E_sub <- Edaphic[keep_rows, , drop = FALSE]
Y_sub <- Year[keep_rows, , drop = FALSE]
C_sub <- Climate[keep_rows, , drop = FALSE]

# Subset UniFrac to same samples (order already matched earlier)
lab <- labels(malva.uni)
U <- as.matrix(malva.uni); rownames(U) <- colnames(U) <- lab
U_sub <- as.dist(U[keep_rows, keep_rows, drop = FALSE])

# Drop zero-variance numeric columns if any
drop_const <- function(df) {
  keep <- vapply(df, function(x) if (is.numeric(x)) var(x, na.rm = TRUE) > 0 else TRUE, logical(1))
  df[, keep, drop = FALSE]
}
E_sub <- drop_const(E_sub); C_sub <- drop_const(C_sub)

# 3-set variance partitioning
varp <- varpart(U_sub, E_sub, Y_sub, C_sub)
print(varp)

# Plot
venn_colors <- c("turquoise4","red3","purple3")
par(bty = "n")
plot(varp, digits = 2, Xnames = c("", "", ""), bg = venn_colors,
     cex = 1.1, id.size = 1.2, lwd = 2, font = 2,
     main = "Variance Partitioning: Edaphic vs Year vs Humidity")
text(0.0,  0.55, "Edaphic",  font = 2)
text(1.0,  0.55, "Year",     font = 2)
text(0.5, -1.40, "Humidity", font = 2)

