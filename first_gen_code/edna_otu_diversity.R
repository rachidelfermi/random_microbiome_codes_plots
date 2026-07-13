#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(ggplot2)
  library(fs)
  library(stringr)
  library(tibble)
  library(ANCOMBC)   # fallback if ANCOMBC2 not installed
})

# ============ USER SETTINGS ============
PATH       <- "/home/bio/Genomics/dada2_github/melvin/species"   # change if needed
setwd(PATH)

# Your inputs
PS_MAMMAL  <- "phyloseq_obj_mammal.rds"
PS_12S     <- "phyloseq_obj_12S.rds"

# Choose which metadata column to map into Group
GROUP_VAR  <- "Campaign"     # e.g., "Location" or "Campaign"

OUTDIR     <- file.path(PATH, "result_and_plot", "DA_OTU")
PREV_MIN   <- 0.10           # drop OTUs present in <10% samples
MIN_COUNT  <- 1              # drop OTUs with total counts <= MIN_COUNT

# Controls (case-insensitive)
CONTROL_PATTERNS <- c(
  "negative\\s*control","positive\\s*control","\\bcontrol\\b",
  "\\bblank\\b","^nc$","^pc$","pos.*control","neg.*control"
)

fs::dir_create(OUTDIR)

# ============ HELPERS ============
is_control_sample <- function(x) {
  x <- tolower(trimws(x))
  any(str_detect(x, str_c(CONTROL_PATTERNS, collapse="|")))
}

# Create Group (and group), drop controls/empty/missing
clean_samples <- function(ps, group_var) {
  sd <- sample_data(ps) %>% as.data.frame()
  
  # trim spaces in all character columns (fixes trailing spaces)
  chr_cols <- vapply(sd, is.character, TRUE)
  sd[chr_cols] <- lapply(sd[chr_cols], function(x) trimws(as.character(x)))
  
  # ensure group_var exists
  if (!(group_var %in% colnames(sd))) {
    stop("Grouping column not found: ", group_var,
         ". Available: ", paste(colnames(sd), collapse=", "))
  }
  
  # --- as you requested: create Group from GROUP_VAR ---
  sd$Group <- sd[[group_var]]
  sd$group <- sd[[group_var]]  # lower-case alias if you need it
  
  # flag controls by scanning all metadata columns
  ctrl_idx <- apply(sd, 1, function(row) any(is_control_sample(row)))
  sd$is_control <- ctrl_idx
  
  # write back
  sample_data(ps) <- sd
  
  # prune controls + zero-counts + missing Group
  ps <- prune_samples(!sd$is_control, ps)
  ps <- prune_samples(sample_sums(ps) > 0, ps)
  keep <- !is.na(sample_data(ps)$Group) & sample_data(ps)$Group != ""
  ps <- prune_samples(keep, ps)
  
  # factorize Group
  sample_data(ps)$Group <- droplevels(factor(sample_data(ps)$Group))
  ps
}

prevalence_filter <- function(ps, prev_min=0.10, min_total=1) {
  if (!taxa_are_rows(ps)) ps <- t(ps)
  nsamp <- nsamples(ps)
  prev  <- apply(otu_table(ps), 1, function(x) sum(x > 0) / nsamp)
  keep_by_prev  <- prev >= prev_min
  keep_by_total <- taxa_sums(ps) > min_total
  prune_taxa(keep_by_prev & keep_by_total, ps)
}

# Standardized plot theme
theme_clean <- function() {
  theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

save_volcano <- function(res, dataset_label, group_var, method, outdir) {
  df <- res %>% filter(!is.na(q_val))
  if (nrow(df) == 0) return(invisible(NULL))
  
  p <- ggplot(df, aes(x = effect, y = -log10(pmax(q_val, 1e-300)))) +
    geom_point(alpha = 0.7) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    labs(
      x = "Effect size (coef)",
      y = expression(-log[10]("FDR (q)")),
      title = paste0("OTU-level differences — ", dataset_label, " (", group_var, ") — ", method)
    ) +
    theme_clean()
  
  fn_base <- file.path(outdir, paste0("volcano_", dataset_label, "_", group_var, "_", method))
  ggsave(paste0(fn_base, ".pdf"), p, width = 7, height = 5)
  ggsave(paste0(fn_base, ".jpeg"), p, width = 7, height = 5, dpi = 300)
}

save_top_barplot <- function(res, dataset_label, group_var, method, outdir, top_n=20) {
  sig <- res %>% filter(!is.na(q_val), q_val < 0.05)
  if (nrow(sig) == 0) return(invisible(NULL))
  
  top <- sig %>%
    arrange(q_val) %>%
    slice_head(n = min(top_n, nrow(sig))) %>%
    mutate(OTU = factor(OTU, levels = rev(OTU)))
  
  p <- ggplot(top, aes(y = OTU, x = effect)) +
    geom_col() +
    geom_vline(xintercept = 0, linetype = "dashed") +
    labs(
      x = "Effect size (coef)",
      y = NULL,
      title = paste0("Top significant OTUs (q<0.05) — ", dataset_label, " — ", method)
    ) +
    theme_clean()
  
  fn_base <- file.path(outdir, paste0("topSig_", dataset_label, "_", group_var, "_", method))
  ggsave(paste0(fn_base, ".pdf"), p, width = 7, height = 6)
  ggsave(paste0(fn_base, ".jpeg"), p, width = 7, height = 6, dpi = 300)
}

# Version-aware DA (ANCOMBC2 if available, else ANCOM-BC1)
run_da <- function(ps, group_var, dataset_label, outdir) {
  if(!taxa_are_rows(ps)) ps <- t(ps)
  
  has_ANCOMBC2_pkg  <- requireNamespace("ANCOMBC2", quietly = TRUE)
  has_ancombc2_in_ANCOMBC <- "ancombc2" %in% getNamespaceExports("ANCOMBC")
  method <- if (has_ANCOMBC2_pkg || has_ancombc2_in_ANCOMBC) "ANCOMBC2" else "ANCOMBC1"
  
  pieces <- list()
  
  if (method == "ANCOMBC2") {
    ancombc2_fn <- if (has_ANCOMBC2_pkg) ANCOMBC2::ancombc2 else ANCOMBC::ancombc2
    # IMPORTANT: we standardized to 'Group' in clean_samples()
    fit <- ancombc2_fn(
      data = ps,
      fix_formula  = "~ Group",
      rand_formula = NULL,
      p_adj_method = "BH",
      prv_cut = 0, lib_cut = 0,
      s0_perc = 0.05,
      alpha = 0.05,
      global = TRUE
    )
    tt <- fit$res
    
    if (!is.null(tt$global)) {
      g <- tt$global %>% tibble::rownames_to_column("OTU")
      colnames(g) <- sub("^W$", "W_global", colnames(g))
      g$term <- "global"
      pieces <- append(pieces, list(g))
    }
    
    if (!is.null(tt$beta) && "Group" %in% names(tt$beta)) {
      beta <- tt$beta$Group %>% tibble::rownames_to_column("OTU")
      se   <- tt$se$Group   %>% tibble::rownames_to_column("OTU")
      W    <- tt$W$Group    %>% tibble::rownames_to_column("OTU")
      pval <- tt$p_val$Group%>% tibble::rownames_to_column("OTU")
      qval <- tt$q_val$Group%>% tibble::rownames_to_column("OTU")
      
      df <- beta %>%
        left_join(se,   by="OTU", suffix=c("", "_se")) %>%
        left_join(W,    by="OTU", suffix=c("", "_W"))  %>%
        left_join(pval, by="OTU", suffix=c("", "_p"))  %>%
        left_join(qval, by="OTU", suffix=c("", "_q"))
      
      bcols <- setdiff(colnames(df), c("OTU",
                                       grep("(_se$|_W$|_p$|_q$)", colnames(df), value=TRUE)))
      
      coef_long <- bind_rows(lapply(bcols, function(base) {
        df %>% select(
          OTU,
          effect = all_of(base),
          se     = all_of(paste0(base, "_se")),
          W      = all_of(paste0(base, "_W")),
          p_val  = all_of(paste0(base, "_p")),
          q_val  = all_of(paste0(base, "_q"))
        ) %>% mutate(term = base)
      }))
      
      pieces <- append(pieces, list(coef_long))
    }
    
  } else {
    fit <- ANCOMBC::ancombc(
      phyloseq = ps,
      formula = "Group",   # use standardized Group
      p_adj_method = "BH",
      zero_cut = 0.90,
      lib_cut = 0,
      global = TRUE
    )
    tt <- fit$res
    
    if (!is.null(tt$global)) {
      g <- tt$global %>% tibble::rownames_to_column("OTU")
      colnames(g) <- sub("^W$", "W_global", colnames(g))
      g$term <- "global"
      pieces <- append(pieces, list(g))
    }
    
    if (!is.null(tt$beta) && "Group" %in% names(tt$beta)) {
      beta <- tt$beta$Group %>% tibble::rownames_to_column("OTU")
      se   <- tt$se$Group   %>% tibble::rownames_to_column("OTU")
      W    <- tt$W$Group    %>% tibble::rownames_to_column("OTU")
      pval <- tt$p_val$Group%>% tibble::rownames_to_column("OTU")
      qval <- tt$q_val$Group%>% tibble::rownames_to_column("OTU")
      
      df <- beta %>%
        left_join(se,   by="OTU", suffix=c("", "_se")) %>%
        left_join(W,    by="OTU", suffix=c("", "_W"))  %>%
        left_join(pval, by="OTU", suffix=c("", "_p"))  %>%
        left_join(qval, by="OTU", suffix=c("", "_q"))
      
      bcols <- setdiff(colnames(df), c("OTU",
                                       grep("(_se$|_W$|_p$|_q$)", colnames(df), value=TRUE)))
      
      coef_long <- bind_rows(lapply(bcols, function(base) {
        df %>% select(
          OTU,
          effect = all_of(base),
          se     = all_of(paste0(base, "_se")),
          W      = all_of(paste0(base, "_W")),
          p_val  = all_of(paste0(base, "_p")),
          q_val  = all_of(paste0(base, "_q"))
        ) %>% mutate(term = base)
      }))
      
      pieces <- append(pieces, list(coef_long))
    }
  }
  
  res <- bind_rows(pieces)
  
  # Attach taxonomy, prevalence, totals
  tx <- tryCatch({ tax_table(ps, errorIfNULL = FALSE) }, error = function(e) NULL)
  if (!is.null(tx)) {
    tax <- as.data.frame(tx) %>% tibble::rownames_to_column("OTU")
    res <- res %>% left_join(tax, by="OTU")
  }
  prev  <- apply(otu_table(ps), 1, function(x) mean(x>0))
  total <- taxa_sums(ps)
  ctx   <- tibble(OTU = names(prev), prevalence = prev, total_count = total[names(prev)])
  res   <- res %>% left_join(ctx, by="OTU")
  
  fn_csv <- file.path(outdir, paste0("DA_table_", dataset_label, "_", group_var, "_", method, ".csv"))
  write.csv(res, fn_csv, row.names = FALSE)
  
  save_volcano(res, dataset_label, group_var, method, outdir)
  save_top_barplot(res, dataset_label, group_var, method, outdir)
  
  message("Saved: ", fn_csv)
  invisible(res)
}

analyze_dataset <- function(ps_file, dataset_label) {
  ps <- readRDS(ps_file)
  
  # 1) create Group/group from GROUP_VAR (as requested), drop controls/empties
  ps <- clean_samples(ps, GROUP_VAR)
  
  # 2) ensure taxa are rows
  if (!taxa_are_rows(ps)) ps <- t(ps)
  
  # 3) prevalence filtering
  ps_f <- prevalence_filter(ps, PREV_MIN, MIN_COUNT)
  
  # 4) run DA (always uses 'Group' internally)
  run_da(ps_f, GROUP_VAR, dataset_label, OUTDIR)
}

# ============ RUN ============
analyze_dataset(PS_12S,    "12S")
analyze_dataset(PS_MAMMAL, "mammal")
