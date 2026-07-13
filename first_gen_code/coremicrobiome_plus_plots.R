#!/usr/bin/env Rscript
############################################################
## Core microbiome workflow (WORKING LOGIC PRESERVED)
## - Parameterized taxonomic level
## - Per-group safe handling (Shoot can fail alone)
## - Core taxa RENORMALIZED to 100%
## - CSV outputs for each group + summaries
############################################################

## ===============================
## 0. USER PARAMETERS
## ===============================
TAX_LEVEL  <- "Genus"      # "Genus", "Family", "Order", "Class", "Phylum"
DETECTION  <- 0.001
PREVALENCE <- 0.5
TOP_N      <- NA            # NA = plot all core taxa

## ===============================
## 1. LIBRARIES
## ===============================
suppressPackageStartupMessages({
  library(fs)
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(ggplot2)
  library(eulerr)
  library(RColorBrewer)
})

## ===============================
## 2. PATHS & INPUT
## ===============================
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisia microbiome analysis_ITS"
setwd(path)

ps <- readRDS("phyloseq_ITS.rds")

core_base_dir <- file.path(path, "result_and_plot", "core_output")
dir_create(core_base_dir)

## ===============================
## 3. SANITY CLEANING
## ===============================
ps <- prune_samples(sample_sums(ps) > 0, ps)

meta <- as(sample_data(ps), "data.frame")
meta$sample_type <- trimws(as.character(meta$sample_type))
meta$sample_type <- factor(
  meta$sample_type,
  levels = c("Root", "Rhizosphere", "Shoot")
)

if (any(is.na(meta$sample_type))) {
  ps <- prune_samples(rownames(meta)[!is.na(meta$sample_type)], ps)
  meta <- as(sample_data(ps), "data.frame")
}

stopifnot(!any(is.na(meta$sample_type)))
sample_data(ps) <- meta

cat("\nReplicates per sample_type:\n")
print(table(meta$sample_type))

## ===============================
## 4. TAXONOMIC AGGLOMERATION
## ===============================
stopifnot(TAX_LEVEL %in% colnames(tax_table(ps)))

ps_tax <- tax_glom(ps, taxrank = TAX_LEVEL, NArm = TRUE)

tx <- as.data.frame(tax_table(ps_tax))
tax_vec <- as.character(tx[[TAX_LEVEL]])
tax_vec[is.na(tax_vec) | tax_vec == ""] <- paste0("Unclassified_", TAX_LEVEL)
taxa_names(ps_tax) <- make.unique(tax_vec)

## ===============================
## 5. HELPER FUNCTION (UNCHANGED)
## ===============================
.mean_comp_for <- function(ps_subset, keep_taxa) {
  if (length(keep_taxa) == 0) return(setNames(numeric(0), character(0)))
  mat <- as(otu_table(ps_subset), "matrix")
  if (!taxa_are_rows(ps_subset)) mat <- t(mat)
  mat <- mat[rownames(mat) %in% keep_taxa, , drop = FALSE]
  cs <- colSums(mat); cs[cs == 0] <- 1
  rel <- sweep(mat, 2, cs, "/")
  rowMeans(rel, na.rm = TRUE)
}

## ===============================
## 6. CORE MICROBIOME FUNCTION
## ===============================
run_core <- function(ps_in, group_col) {
  
  outdir <- file.path(core_base_dir, group_col)
  dir_create(outdir)
  
  ps_comp <- microbiome::transform(ps_in, "compositional")
  md <- as(sample_data(ps_comp), "data.frame")
  groups <- factor(md[[group_col]])
  lvls <- levels(groups)
  
  core_lists <- list()
  group_means <- list()
  
  for (lev in lvls) {
    
    keep_ids <- rownames(md)[groups == lev]
    if (length(keep_ids) == 0) next
    
    ps_g <- prune_samples(keep_ids, ps_comp)
    
    core_taxa <- microbiome::core_members(
      ps_g,
      detection  = DETECTION,
      prevalence = PREVALENCE
    )
    
    # Skip only if truly empty
    if (length(core_taxa) == 0) {
      message("⚠ No core taxa for ", lev, " → group dropped")
      next
    }
    
    mean_rel <- .mean_comp_for(ps_g, core_taxa)
    
    # ---- RENORMALIZE CORE TO 100% ----
    mean_rel <- mean_rel / sum(mean_rel)
    
    core_lists[[lev]]  <- core_taxa
    group_means[[lev]] <- mean_rel
    
    ## ---- SAVE PER-GROUP CSV ----
    write.csv(
      tibble(
        Taxon = names(mean_rel),
        MeanRelativeAbundance = as.numeric(mean_rel)
      ) |> arrange(desc(MeanRelativeAbundance)),
      file.path(outdir, paste0("core_", TAX_LEVEL, "_", lev, ".csv")),
      row.names = FALSE
    )
  }
  
  if (length(group_means) == 0) {
    stop("❌ No core taxa detected in any sample_type.")
  }
  
  lvls <- names(group_means)
  
  ## ===============================
  ## 7. SAVE UNION / INTERSECTION
  ## ===============================
  union_taxa <- sort(unique(unlist(core_lists[lvls])))
  inter_taxa <- Reduce(intersect, core_lists[lvls])
  
  write.csv(data.frame(Taxon = union_taxa),
            file.path(outdir, "core_union.csv"),
            row.names = FALSE)
  
  write.csv(data.frame(Taxon = inter_taxa),
            file.path(outdir, "core_intersection.csv"),
            row.names = FALSE)
  
  ## ===============================
  ## 8. PRESENCE MATRIX
  ## ===============================
  presence <- do.call(
    cbind,
    lapply(lvls, function(l) as.integer(union_taxa %in% core_lists[[l]]))
  )
  colnames(presence) <- lvls
  
  write.csv(
    data.frame(Taxon = union_taxa, presence, check.names = FALSE),
    file.path(outdir, "core_presence_matrix.csv"),
    row.names = FALSE
  )
  
  ## ===============================
  ## 9. LONG FORMAT (FOR PLOTTING)
  ## ===============================
  core_long <- bind_rows(lapply(lvls, function(l) {
    tibble(
      sample_type = l,
      Taxon = names(group_means[[l]]),
      MeanRelativeAbundance = as.numeric(group_means[[l]])
    )
  }))
  
  write.csv(
    core_long,
    file.path(outdir, paste0("core_composition_long_", TAX_LEVEL, ".csv")),
    row.names = FALSE
  )
  
  ## ===============================
  ## 10. PALETTE (RANKED SET3)
  ## ===============================
  tax_order <- core_long %>%
    group_by(Taxon) %>%
    summarise(total = sum(MeanRelativeAbundance), .groups = "drop") %>%
    arrange(desc(total)) %>%
    pull(Taxon)
  
  base_pal <- brewer.pal(12, "Set3")
  pal <- base_pal[seq_len(min(length(base_pal), length(tax_order)))]
  names(pal) <- tax_order[seq_along(pal)]
  
  core_long$Taxon <- factor(core_long$Taxon, levels = tax_order)
  
  ## ===============================
  ## 11. BARPLOT (100% STACK)
  ## ===============================
  p <- ggplot(core_long,
              aes(x = sample_type, y = MeanRelativeAbundance, fill = Taxon)) +
    geom_bar(stat = "identity",
             position = position_stack(reverse = TRUE),
             width = 0.8,
             color = "white",
             linewidth = 0.25) +
    scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
    scale_fill_manual(values = pal) +
    labs(
      x = "Sample type",
      y = "Relative abundance (within core)",
      fill = TAX_LEVEL,
      title = paste("Core microbiome (", TAX_LEVEL, ")", sep = "")
    ) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major.x = element_blank(),
          axis.text.x = element_text(face = "bold"))
  
  print(p)
  ggsave(file.path(outdir, "core_composition.png"),
         p, width = 9, height = 5.5, dpi = 300)
  
  invisible(NULL)
}

## ===============================
## 12. RUN CORE (BY sample_type)
## ===============================
run_core(ps_tax, group_col = "sample_type")

message("\n✅ Core microbiome analysis completed.")
message("📁 Output directory: ", core_base_dir)
message("🔬 Taxonomic level used: ", TAX_LEVEL)
