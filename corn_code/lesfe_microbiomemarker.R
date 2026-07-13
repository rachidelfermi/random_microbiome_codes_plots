# 1. Load necessary packages
suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiomeMarker)
  library(MASS)
  library(ggplot2)
  library(fs)
  library(dplyr)
  library(tibble)
  library(ComplexHeatmap)
})

# 2. Set working directory and load data
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS" # CHANGE ME
setwd(path)
ps <- base::readRDS("phyloseq_obj_its.rds")

# -------- helper: run your full pipeline once for any subset + grouping --------
run_block <- function(ps_in, analysis_name, group_var = c("Plant","Type")) {
  
  group_var <- match.arg(group_var)
  
  # --------- copy of your block starts here (only minimal changes) ---------
  
  ps2 <- ps_in
  ps2 <- prune_samples(sample_sums(ps2) > 200, ps2)
  physeq_phylum <- tax_glom(ps2, taxrank = "Family")
  
  # Optional: Replace NA or empty family names with "Unclassified"
  tax_table(physeq_phylum)[, "Family"] <- as.character(tax_table(physeq_phylum)[, "Family"])
  tax_table(physeq_phylum)[is.na(tax_table(physeq_phylum)[, "Family"]) | tax_table(physeq_phylum)[, "Family"] == "", "Family"] <- "Unclassified"
  
  # Filter out low abundance taxa (keep families with total abundance > 10)
  physeq_phylum_filtered <- prune_taxa(taxa_sums(physeq_phylum) > 100, physeq_phylum)
  physeq_obj <- physeq_phylum_filtered
  
  # Normalize Type labels just in case (so Root/Rhizosphere are consistent)
  if ("Type" %in% colnames(sample_data(physeq_obj))) {
    sd0 <- sample_data(physeq_obj)
    sd0$Type <- as.character(sd0$Type)
    sd0$Type <- trimws(sd0$Type)
    sd0$Type[sd0$Type %in% c("Root","Roots","root","roots")] <- "Root"
    sd0$Type[sd0$Type %in% c("Rhizo","Rhizosphere","rhizo","rhizosphere","Rizo","Rizhosphere")] <- "Rhizosphere"
    sd0$Type <- factor(sd0$Type, levels = c("Root","Rhizosphere"))
    sample_data(physeq_obj) <- sd0
  }
  
  # 3. Create output path (one folder per analysis)
  alppath <- file.path(path, "result_and_plot", "lefse", analysis_name)
  fs::dir_create(alppath)
  
  # 4. Prepare sample metadata — set Group according to requested grouping
  if (!group_var %in% colnames(sample_data(physeq_obj)))
    stop(paste0("Grouping variable '", group_var, "' not found in sample_data."))
  
  # drop analyses that don't have >= 2 levels
  lvls <- unique(as.character(sample_data(physeq_obj)[[group_var]]))
  lvls <- lvls[!is.na(lvls) & nzchar(lvls)]
  if (length(lvls) < 2) {
    message("Skipping '", analysis_name, "' because '", group_var, "' has < 2 levels.")
    return(invisible(NULL))
  }
  
  sample_data(physeq_obj)$Group <- as.factor(sample_data(physeq_obj)[[group_var]])
  group <- "Group"
  color_length <- length(unique(sample_data(physeq_obj)$Group))
  
  # 5. Filter taxa by prevalence (>10% samples)
  physeq_filtered <- prune_taxa(
    (apply(otu_table(physeq_obj), 1, function(x) sum(x > 0)) / nsamples(physeq_obj)) > 0.1,
    physeq_obj
  )
  
  # 6. Run LEfSe
  lefse_result <- run_lefse(
    physeq_filtered,
    group = group,
    norm = "CPM",
    kw_cutoff = 0.01,
    wilcoxon_cutoff = 0.01,
    lda_cutoff = 4
  )
  
  # 7. Run edgeR
  edger_result <- run_edger(
    physeq_filtered,
    group = group,
    pvalue_cutoff = 0.01,
    p_adjust = "fdr"
  )
  
  # 8. Save marker tables
  lefse_table <- marker_table(lefse_result)
  edge_table  <- marker_table(edger_result)
  
  saveRDS(lefse_table, file = file.path(alppath, paste0(group, "_lefse_table.rds")))
  saveRDS(edge_table,  file = file.path(alppath, paste0(group, "_edge_table.rds")))
  write.csv(as_tibble(lefse_table), file.path(alppath, paste0(group, "_lefse_table.csv")), row.names = FALSE)
  write.csv(as_tibble(edge_table),  file.path(alppath, paste0(group, "_edge_table.csv")),  row.names = FALSE)
  
  # 9. Plot abundance (LEfSe)
  p_abd <- plot_abundance(lefse_result, group = group)
  ggsave(file.path(alppath, paste0(group, "_plot_abundance.pdf")),  p_abd, width = 9, height = 11)
  ggsave(file.path(alppath, paste0(group, "_plot_abundance.jpeg")), p_abd, width = 9, height = 11)
  saveRDS(p_abd, file.path(alppath, paste0(group, "_plot_abundance.rds")))
  
  # 10. Plot heatmap (edgeR)
  p_heat <- plot_heatmap(edger_result, transform = "log10p", max_label_len = 30, group = group)
  pdf(file.path(alppath, paste0(group, "_plot_heatmap.pdf")), width = 7, height = 8)
  draw(p_heat, heatmap_legend_side = "right")
  dev.off()
  jpeg(file.path(alppath, paste0(group, "_plot_heatmap.jpeg")), width = 700, height = 900)
  draw(p_heat, heatmap_legend_side = "right")
  dev.off()
  saveRDS(p_heat, file.path(alppath, paste0(group, "_plot_heatmap.rds")))
  
  # 11. LDA bar plot (LEfSe)
  p_bar_lefse <- plot_ef_bar(lefse_result)
  ggsave(file.path(alppath, paste0(group, "_plot_ef_bar_lefse.pdf")),  p_bar_lefse, width = 9, height = 11)
  ggsave(file.path(alppath, paste0(group, "_plot_ef_bar_lefse.jpeg")), p_bar_lefse, width = 9, height = 11)
  saveRDS(p_bar_lefse, file.path(alppath, paste0(group, "_plot_ef_bar_lefse.rds")))
  
  # 12. LDA dot plot (LEfSe)
  p_dot_lefse <- plot_ef_dot(lefse_result)
  ggsave(file.path(alppath, paste0(group, "_plot_ef_dot_lefse.pdf")),  p_dot_lefse, width = 8, height = 9)
  ggsave(file.path(alppath, paste0(group, "_plot_ef_dot_lefse.jpeg")), p_dot_lefse, width = 8, height = 9)
  saveRDS(p_dot_lefse, file.path(alppath, paste0(group, "_plot_ef_dot_lefse.rds")))
  
  # 13. edgeR bar plot
  p_bar_edger <- plot_ef_bar(edger_result)
  ggsave(file.path(alppath, paste0(group, "_plot_ef_bar_edger.pdf")),  p_bar_edger, width = 8, height = 9)
  ggsave(file.path(alppath, paste0(group, "_plot_ef_bar_edger.jpeg")), p_bar_edger, width = 8, height = 9)
  saveRDS(p_bar_edger, file.path(alppath, paste0(group, "_plot_ef_bar_edger.rds")))
  
  # 14. LEfSe cladogram
  color_length <- length(unique(lefse_result@marker_table$enrich_group))
  palette <- c('darkgreen', 'red', "blue", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF")
  selected_colors <- palette[1:color_length]
  p_clado <- plot_cladogram(lefse_result, clade_label_level = 5, color = selected_colors, only_marker = TRUE)
  
  ggsave(file.path(alppath, paste0(group, "_plot_cladogram.pdf")),  p_clado, width = 15, height = 10)
  ggsave(file.path(alppath, paste0(group, "_plot_cladogram.jpeg")), p_clado, width = 15, height = 10)
  saveRDS(p_clado, file.path(alppath, paste0(group, "_plot_cladogram.rds")))
  
  message("Finished: ", analysis_name, " -> ", alppath)
  invisible(NULL)
  # --------- copy of your block ends here ---------
}

# =========================
# RUN ALL THREE ANALYSES
# =========================

## 1) Corn vs Wheat  (group = Plant)
run_block(
  ps_in        = ps,                       # all samples
  analysis_name = "Plant_Corn_vs_Wheat",   # outputs go to result_and_plot/lefse/Plant_Corn_vs_Wheat
  group_var     = "Plant"
)

## 2) Within Corn: Root vs Rhizosphere (group = Type)
md_all <- as(sample_data(ps), "data.frame")
corn_ids <- rownames(md_all)[md_all$Plant == "Corn"]
ps_corn <- prune_samples(corn_ids, ps)

run_block(
  ps_in         = ps_corn,                 # Corn-only samples
  analysis_name = "Corn_Root_vs_Rhizosphere",
  group_var     = "Type"
)

## 3) Within Wheat: Root vs Rhizosphere (group = Type)
wheat_ids <- rownames(md_all)[md_all$Plant == "Wheat"]
ps_wheat <- prune_samples(wheat_ids, ps)

run_block(
  ps_in         = ps_wheat,                # Wheat-only samples
  analysis_name = "Wheat_Root_vs_Rhizosphere",
  group_var     = "Type"
)

message("All analyses completed.")
