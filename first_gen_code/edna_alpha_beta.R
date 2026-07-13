#!/usr/bin/env Rscript

# ========= user config =========
group <- "Campaign"   # or "Location"
path  <- "/home/bio/Genomics/dada2_github/melvin/family"

# ========= libs =========
suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(fs)
  library(vegan)
  library(ggplot2)
})

# ========= constants =========
CONTROL_PATTERNS <- c(
  "negative\\s*control","positive\\s*control","\\bcontrol\\b",
  "\\bblank\\b","^nc$","^pc$","pos.*control","neg.*control"
)

setwd(path)
out_root <- file.path(path, "result_and_plot", "Base_diversity")
dir_create(out_root)

# ========= PALETTE (12 colors) =========
# Well-known qualitative palette (ColorBrewer Set3 12)
PALETTE_12 <- c(
  "#FB8072","#FDB462","#BEBADA","#A65628",
  "#80B1D3","#984EA3","#B3DE69","#FCCDE5",
  "#D9D9D9","#BC80BD","#CCEBC5","#66C2A5"
)

get_group_colors <- function(grp_vec) {
  lvls <- levels(factor(grp_vec))
  k <- length(lvls)
  cols <- if (k <= 12) PALETTE_12[seq_len(k)] else rep(PALETTE_12, length.out = k)
  names(cols) <- lvls
  cols
}

# ========= helpers =========
alpha_metrics <- function(ps) {
  otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
  x <- t(otu)  # rows = samples
  S <- vegan::specnumber(x)
  H <- vegan::diversity(x, index = "shannon")
  sim <- vegan::diversity(x, index = "simpson")
  invsim <- vegan::diversity(x, index = "invsimpson")
  est <- vegan::estimateR(x)
  data.frame(
    SampleID = rownames(x),
    Shannon = H,
    Simpson = sim,
    Inv_Simpson = invsim,
    Pielou_evenness = ifelse(S > 1, H / log(S), NA_real_),
    Richness = S,
    Chao1 = est[2, ],
    ACE = est[4, ],
    check.names = TRUE
  )
}

# single boxplot with dynamic colors; KW if >2, Wilcoxon if ==2
plot_alpha <- function(df, metric, grp, outfile_png) {
  df <- df %>% filter(!is.na(.data[[metric]]), !is.na(.data[[grp]]))
  if (nrow(df) == 0) return(invisible(NULL))
  df[[grp]] <- factor(df[[grp]])
  k <- nlevels(df[[grp]])
  if (k < 2) return(invisible(NULL))
  cols <- get_group_colors(df[[grp]])
  
  p <- ggplot(df, aes(x = .data[[grp]], y = .data[[metric]], fill = .data[[grp]], color = .data[[grp]])) +
    geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.9) +
    geom_jitter(width = 0.15, alpha = 0.7, size = 1.6, show.legend = FALSE) +
    scale_fill_manual(values = cols) +
    scale_color_manual(values = cols) +
    theme_bw(base_size = 12) +
    labs(x = grp, y = metric, title = paste0(metric, " by ", grp))
  ggsave(outfile_png, p, width = 8, height = 5.5, dpi = 300)
  
  # stats -> CSV (Wilcoxon for 2 groups; Kruskal for >2)
  if (k == 2) {
    g <- levels(df[[grp]])
    pval <- suppressWarnings(wilcox.test(df[[metric]][df[[grp]] == g[1]],
                                         df[[metric]][df[[grp]] == g[2]])$p.value)
    write.csv(data.frame(test = "wilcox", group1 = g[1], group2 = g[2],
                         p_value = pval),
              sub("\\.png$", "_pvalues.csv", outfile_png), row.names = FALSE)
  } else {
    kw <- kruskal.test(df[[metric]] ~ df[[grp]])
    write.csv(data.frame(test = "kruskal", df = kw$parameter,
                         stat = unname(kw$statistic), p_value = kw$p.value),
              sub("\\.png$", "_pvalues.csv", outfile_png), row.names = FALSE)
  }
}

# do Bray & Jaccard PCoA + PERMANOVA with dynamic colors
beta_and_pcoa <- function(ps, grp, outdir, tag) {
  dir_create(outdir)
  sdf <- as(sample_data(ps), "data.frame")
  if (!grp %in% names(sdf)) stop(sprintf("Grouping column '%s' not in metadata.", grp))
  
  mat <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) mat <- t(mat)
  
  dist_list <- list(
    bray = vegan::vegdist(mat, method = "bray"),
    jaccard = vegan::vegdist(mat > 0, method = "jaccard", binary = TRUE)
  )
  
  for (dname in names(dist_list)) {
    d <- dist_list[[dname]]
    
    # PCoA
    ord <- ape::pcoa(d)
    axes <- as.data.frame(ord$vectors[, 1:3, drop = FALSE])
    axes$SampleID <- rownames(axes)
    axes <- axes %>% left_join(sdf %>% mutate(SampleID = rownames(sdf)), by = "SampleID")
    write.csv(axes, file.path(outdir, paste0("beta_pcoa_scores_", dname, "_", tag, "_by_", grp, ".csv")), row.names = FALSE)
    
    # colors based on group levels present
    gfac <- factor(axes[[grp]])
    cols <- get_group_colors(gfac)
    
    # plot
    p <- ggplot(axes, aes(x = Axis.1, y = Axis.2, color = .data[[grp]])) +
      geom_point(size = 2.2, alpha = 0.95) +
      scale_color_manual(values = cols) +
      theme_bw(base_size = 12) +
      labs(title = paste("PCoA -", toupper(dname), "|", tag, "by", grp),
           x = "PCoA1", y = "PCoA2")
    ggsave(file.path(outdir, paste0("beta_pcoa_", dname, "_", tag, "_by_", grp, ".png")), p, width = 7.5, height = 5.5, dpi = 300)
    
    # PERMANOVA
    form <- stats::as.formula(paste0("d ~ ", grp))
    ad <- vegan::adonis2(form, data = sdf, permutations = 999)
    ad_df <- as.data.frame(ad); ad_df$Term <- rownames(ad_df); rownames(ad_df) <- NULL
    write.csv(ad_df, file.path(outdir, paste0("permanova_", dname, "_", tag, "_by_", grp, ".csv")), row.names = FALSE)
  }
}

# control detection on CURRENT ps
detect_controls <- function(ps) {
  pat <- paste(CONTROL_PATTERNS, collapse = "|")
  meta <- as(sample_data(ps), "data.frame")
  is_meta <- apply(meta, 1, function(x) any(grepl(pat, tolower(as.character(x)), perl = TRUE)))
  is_name <- grepl(pat, tolower(sample_names(ps)))
  is_meta | is_name
}

# main per RDS
process_ps <- function(ps_file, tag, grp) {
  message("=== ", tag, " ===")
  outdir_alpha <- file.path(out_root, paste0("alpha_", tag))
  outdir_beta  <- file.path(out_root, paste0("beta_", tag))
  dir_create(outdir_alpha); dir_create(outdir_beta)
  
  ps <- readRDS(ps_file)
  
  # step1: low reads
  ps <- prune_samples(sample_sums(ps) > 2, ps)
  
  # step2: detect controls on CURRENT ps
  is_control <- detect_controls(ps)
  
  # step3: drop controls
  ps <- prune_samples(!is_control, ps)
  
  if (nsamples(ps) < 2) stop(paste0("Not enough samples after filtering in ", tag))
  
  # ====== ALPHA ======
  alp <- alpha_metrics(ps)
  meta <- as(sample_data(ps), "data.frame") %>% mutate(SampleID = rownames(.))
  alp <- alp %>% left_join(meta, by = "SampleID")
  
  # save combined alpha table
  write.csv(alp, file.path(outdir_alpha, paste0("alpha_metrics_with_metadata_", tag, "_by_", grp, ".csv")), row.names = FALSE)
  
  # save each metric separately + plot + stats (using dynamic colors)
  metrics <- c("Shannon","Simpson","Inv_Simpson","Pielou_evenness","Richness","Chao1","ACE")
  for (m in metrics) {
    vals <- alp %>% select(SampleID, !!sym(grp), !!sym(m))
    write.csv(vals, file.path(outdir_alpha, paste0("alpha_", m, "_", tag, "_by_", grp, "_values.csv")), row.names = FALSE)
    summ <- vals %>% group_by(.data[[grp]]) %>%
      summarise(n = dplyr::n(), mean = mean(.data[[m]], na.rm = TRUE),
                sd = sd(.data[[m]], na.rm = TRUE), median = median(.data[[m]], na.rm = TRUE),
                IQR = IQR(.data[[m]], na.rm = TRUE), .groups = "drop")
    write.csv(summ, file.path(outdir_alpha, paste0("alpha_", m, "_", tag, "_by_", grp, "_summary.csv")), row.names = FALSE)
    
    plot_alpha(alp %>% rename(!!grp := all_of(grp)), m, grp,
               file.path(outdir_alpha, paste0("alpha_", m, "_", tag, "_by_", grp, ".png")))
  }
  
  # ====== BETA (PCoA + PERMANOVA) ======
  beta_and_pcoa(ps, grp, outdir_beta, tag)
  
  message("Done: ", tag)
}

# ========= RUN for mammal and 12S =========
process_ps("phyloseq_obj_mammal.rds", "mammal", group)
process_ps("phyloseq_obj_12s.rds",     "12S",    group)
