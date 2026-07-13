## ================================================================
## Fig. 4 — Effect sizes of environmental predictors on NRI / NTI
## Soil only: phyloseq -> NRI/NTI -> LM (scaled) -> 1×2 plot
## ================================================================

suppressPackageStartupMessages({
  library(phyloseq); library(ape); library(microeco)
  library(picante); library(vegan)
  library(tidyverse); library(broom); library(ggpubr)
})

set.seed(123)

# ---- Paths ----
WORKDIR   <- "/home/bio/Genomics/dada2_github/salma_data_harmala"
PS_RDS    <- "phyloseq_obj_Salma-all.rds"
TREEFILE  <- "iqtree_all_data.treefile"
ENV_PATH  <- "metadata_file_Env.csv"

# ---- Only this group ----
TARGET_GROUPS <- "Soil"

# Choose predictors (NULL = auto use all numeric env columns)
FORCE_PREDICTORS <- NULL

# Pretty labels
VAR_LABELS <- c(
  "Total_P"="Total P","Total_N"="Total N","Total_K"="Total K",
  "Total_C"="Total C","RDW"="RDW","MAT"="MAT",
  "Distance_to_coastline"="Distance to coastline",
  "C_N_Ratio"="C:N Ratio","AP"="AP"
)

# ------------------------------------------------
# 1) Load phyloseq, attach tree, create Group
# ------------------------------------------------
setwd(WORKDIR)
ps <- readRDS(PS_RDS)
sample_data(ps)$Group <- sample_data(ps)$Samples
phy_tree(ps) <- read.tree(TREEFILE)

mt <- phyloseq2meco(ps)
dataset <- if (inherits(mt, "microtable")) mt else mt$microtable
dataset$tidy_dataset()
stopifnot(!is.null(dataset$phylo_tree))
dataset$sample_table$Group <- factor(dataset$sample_table$Group)

# Keep only Soil everywhere
if (!("Soil" %in% levels(dataset$sample_table$Group))) {
  stop("'Soil' not found in Group levels: ", paste(levels(dataset$sample_table$Group), collapse=", "))
}
dataset$sample_table <- droplevels(dataset$sample_table[dataset$sample_table$Group == "Soil", , drop = FALSE])
ps <- prune_samples(rownames(dataset$sample_table), ps)

# -------------------------------------------------------------------
# 2) Compute per-sample NRI & NTI (Soil only)
# -------------------------------------------------------------------
message("Computing NRI/NTI for Soil …")
tn <- trans_nullmodel$new(dataset, group = "Group", select_group = "Soil", filter_thres = 0.0005)

ok <- TRUE
tryCatch({
  tn$cal_NRI(null.model = "taxa.labels", abundance.weighted = TRUE, runs = 500)
  tn$cal_NTI(null.model = "taxa.labels", abundance.weighted = TRUE, runs = 500)
}, error = function(e){ ok <<- FALSE })

if (!ok) {
  # fallback via picante
  ps_g <- prune_samples(rownames(dataset$sample_table), ps)
  ps_g <- prune_taxa(taxa_sums(ps_g) > 0, ps_g)
  comm <- as(otu_table(ps_g), "matrix"); if (taxa_are_rows(ps_g)) comm <- t(comm)
  phy  <- phy_tree(ps_g)
  mpd_obs  <- picante::mpd(comm, cophenetic(phy), abundance.weighted = TRUE)
  mntd_obs <- picante::mntd(comm, cophenetic(phy), abundance.weighted = TRUE)
  runs <- 500
  mpd_null <- replicate(runs, {
    phy_shuf <- phy; phy_shuf$tip.label <- sample(phy$tip.label)
    picante::mpd(comm, cophenetic(phy_shuf), abundance.weighted = TRUE)
  })
  mntd_null <- replicate(runs, {
    phy_shuf <- phy; phy_shuf$tip.label <- sample(phy$tip.label)
    picante::mntd(comm, cophenetic(phy_shuf), abundance.weighted = TRUE)
  })
  NRI <- (rowMeans(mpd_null, na.rm=TRUE) - mpd_obs) / apply(mpd_null, 1, sd, na.rm=TRUE)
  NTI <- (rowMeans(mntd_null,na.rm=TRUE) - mntd_obs) / apply(mntd_null,1, sd, na.rm=TRUE)
  tn$res_NRI <- data.frame(NRI = as.numeric(NRI)); rownames(tn$res_NRI) <- rownames(comm)
  tn$res_NTI <- data.frame(NTI = as.numeric(NTI)); rownames(tn$res_NTI) <- rownames(comm)
}

nri_nti_by_sample <- tn$res_NRI %>% rownames_to_column("Sample") %>%
  left_join(tn$res_NTI %>% rownames_to_column("Sample"), by = "Sample") %>%
  mutate(Group = "Soil")

# -----------------------------------------------------
# 3) Load env & pick predictors (Soil samples only)
# -----------------------------------------------------
env <- read.csv(ENV_PATH, row.names = 1, check.names = FALSE) %>%
  tibble::rownames_to_column("Sample")

common <- intersect(nri_nti_by_sample$Sample, env$Sample)
nri_nti_by_sample <- filter(nri_nti_by_sample, Sample %in% common)
env <- filter(env, Sample %in% common)

if (is.null(FORCE_PREDICTORS)) {
  num_cols <- names(env)[vapply(env, is.numeric, logical(1))]
  PREDICTORS <- setdiff(num_cols, "Sample")
} else {
  PREDICTORS <- FORCE_PREDICTORS
  missing <- setdiff(PREDICTORS, names(env))
  if (length(missing) > 0) stop("Missing predictors in ENV: ", paste(missing, collapse=", "))
}
stopifnot(length(PREDICTORS) > 0)
env[PREDICTORS] <- lapply(env[PREDICTORS], function(x) suppressWarnings(as.numeric(x)))

df_full <- nri_nti_by_sample %>% left_join(env, by = "Sample")

# ---------------------------------------------------
# 4) Fit LM (scaled predictors) for Soil: NRI and NTI
# ---------------------------------------------------
fit_one <- function(dat, response, predictors) {
  dat2 <- dat %>% select(all_of(c("Sample","Group", response, predictors))) %>% drop_na()
  if (nrow(dat2) < (length(predictors) + 5)) return(NULL)
  X <- dat2 %>% select(all_of(predictors)) %>% mutate(across(everything(), scale))
  fml <- reformulate(colnames(X), response = response)
  dat_model <- bind_cols(dat2 %>% select(all_of(response)), X)
  m  <- lm(fml, data = dat_model)
  td <- broom::tidy(m, conf.int = TRUE) %>% filter(term != "(Intercept)")
  gl <- broom::glance(m)
  td %>% mutate(Group = "Soil", Metric = response, devexp = 100 * gl$adj.r.squared)
}

coefs <- bind_rows(
  fit_one(df_full, "NRI", PREDICTORS),
  fit_one(df_full, "NTI", PREDICTORS)
)
stopifnot(nrow(coefs) > 0)

coefs <- coefs %>%
  mutate(
    stars = case_when(
      is.na(p.value) ~ "",
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE ~ ""
    ),
    term_lab = recode(term, !!!VAR_LABELS, .default = term)
  )

# ---------------------------------------------------
# 5) Plot helper & final 1×2 figure (a: NRI, b: NTI)
# ---------------------------------------------------
coef_color <- "#7B61FF"
plot_effects <- function(sub, metric_tag){
  sub <- sub %>% mutate(term_lab = factor(term_lab, levels = rev(unique(term_lab))))
  x_rng <- range(c(sub$conf.low, sub$conf.high), na.rm = TRUE); x_pad <- diff(x_rng) * 0.15
  x_lim <- c(x_rng[1] - x_pad, x_rng[2] + x_pad)
  
  ggplot(sub, aes(x = estimate, y = term_lab)) +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                   height = 0, linewidth = 0.9, color = coef_color, alpha = 0.9) +
    geom_point(size = 2.3, color = coef_color) +
    geom_vline(xintercept = 0, linetype = 3, linewidth = 0.6) +
    geom_text(aes(x = pmax(conf.high, estimate), y = term_lab, label = stars),
              hjust = -0.4, vjust = 0.5, color = coef_color, size = 4) +
    coord_cartesian(xlim = x_lim) +
    labs(x = "Effect size (Estimate)", y = NULL, title = paste0(unique(sub$Metric))) +
    theme_bw(base_size = 12) +
    theme(axis.text.y = element_text(face = "bold"),
          axis.text.x = element_text(face = "bold"),
          axis.title.x = element_text(face = "bold")) +
    annotate("text",
             x = x_lim[1] + 0.02 * diff(x_lim),
             y = length(levels(sub$term_lab)) + 0.6,
             label = paste0("Deviance explained: ", sprintf("%.2f", pmax(0, unique(sub$devexp)[1])), "%"),
             hjust = 0, vjust = 1, size = 3.6, color = "grey20")
}

p_soil_nri <- plot_effects(filter(coefs, Metric == "NRI"), "a)")
p_soil_nti <- plot_effects(filter(coefs, Metric == "NTI"), "b)")

fig_soil <- ggpubr::ggarrange(p_soil_nri, p_soil_nti, ncol = 2, nrow = 1)
print(fig_soil)

ggsave("Fig4_effect_sizes_Soil.png", fig_soil, width = 10, height = 5, dpi = 300)
ggsave("Fig4_effect_sizes_Soil.pdf", fig_soil, width = 10, height = 5)
