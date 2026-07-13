# ================================
# microeco differential analyses
# (A) Corn vs Wheat  (between plant)
# (B) Root vs Rhizosphere within Corn
# (C) Root vs Rhizosphere within Wheat
# ================================

suppressPackageStartupMessages({
  library(microeco)
  library(phyloseq)
  library(file2meco)
  library(magrittr)
  library(ggplot2)
  library(aplot)
  library(dplyr)
  library(fs)
})

# ---------- Config ----------
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"  # <-- CHANGE IF NEEDED
setwd(path)
ps <- base::readRDS("phyloseq_obj_its.rds")

# output root
base_out <- file.path(path, "result_and_plot", "microeco_lefse")
fs::dir_create(base_out)

# plot limits
topN_abund <- 20     # how many to show in abundance / RF plots
topN_clado <- 100     # max features in cladogram
lda_threshold <- 3   # for LEfSe bar plotting

# ---------- Helpers ----------
# Normalize Type labels and keep only Corn/Wheat
normalize_metadata <- function(ps) {
  sdf <- as(sample_data(ps), "data.frame")
  
  # Standardize Type
  Type_std <- as.character(sdf$Type)
  Type_std <- trimws(Type_std)
  Type_std[Type_std %in% c("Root","Roots","root","roots")] <- "Root"
  Type_std[Type_std %in% c("Rhizo","Rhizosphere","rhizo","rhizosphere","Rizo","Rizhosphere")] <- "Rhizosphere"
  sdf$Type <- factor(Type_std, levels = c("Root","Rhizosphere"))
  
  # Keep only Corn/Wheat plants if present
  if ("Plant" %in% names(sdf)) {
    keep_plants <- c("Corn","Wheat")
    keep <- sdf$Plant %in% keep_plants
    ps <- prune_samples(rownames(sdf)[keep], ps)
    sdf <- as(sample_data(ps), "data.frame")
    # re-apply standardized Type after pruning
    Type_std <- as.character(sdf$Type)
    Type_std <- trimws(Type_std)
    Type_std[Type_std %in% c("Root","Roots","root","roots")] <- "Root"
    Type_std[Type_std %in% c("Rhizo","Rhizosphere","rhizo","rhizosphere","Rizo","Rizhosphere")] <- "Rhizosphere"
    sdf$Type <- factor(Type_std, levels = c("Root","Rhizosphere"))
    sample_data(ps) <- sdf
  }
  
  ps
}

# One analysis runner: builds a Group column and runs LEfSe, RF, Wilcoxon
run_microeco_analysis <- function(ps_in, analysis_name, group_field = c("Plant","Type"),
                                  topN_abund = 20, topN_clado = 50, lda_threshold = 3) {
  
  group_field <- match.arg(group_field)
  
  # Basic QC and prep
  ps2 <- prune_samples(sample_sums(ps_in) > 200, ps_in)
  
  # Ensure the grouping field exists & has >=2 levels
  sdf <- as(sample_data(ps2), "data.frame")
  if (!group_field %in% names(sdf)) {
    message("Skipping ", analysis_name, " — grouping field '", group_field, "' not found.")
    return(invisible(NULL))
  }
  lv <- unique(as.character(sdf[[group_field]]))
  lv <- lv[!is.na(lv) & nzchar(lv)]
  if (length(lv) < 2) {
    message("Skipping ", analysis_name, " — grouping field '", group_field, "' has <2 levels.")
    return(invisible(NULL))
  }
  
  # Set Group column used by microeco diffs
  sdf$Group <- factor(sdf[[group_field]])
  sample_data(ps2) <- sdf
  
  # Convert to microeco
  mt <- file2meco::phyloseq2meco(ps2)
  
  # Output folder
  out_dir <- file.path(base_out, analysis_name)
  fs::dir_create(out_dir)
  
  # Helper for filenames
  make_file <- function(prefix, ext = "png") file.path(out_dir, paste0(prefix, ".", ext))
  
  # ------------- LEfSe -------------
  t_lefse <- trans_diff$new(dataset = mt, method = "lefse", group = "Group")
  # Bar (LDA)
  g <- t_lefse$plot_diff_bar(threshold = lda_threshold)
  ggsave(make_file("lefse_LDA_bar"), g, width = 8, height = 10)
  # Top-N abundance of significant taxa (if any)
  g <- t_lefse$plot_diff_abund(use_number = if (is.finite(topN_abund)) 1:topN_abund else NULL,
                               fill = "Group", alpha = 0.8, add_sig = TRUE)
  ggsave(make_file("lefse_TopAbundance"), g, width = 10, height = 9)
  # Cladogram
  g <- t_lefse$plot_diff_cladogram(use_taxa_num = 200,
                                   use_feature_num = min(200, topN_clado),
                                   clade_label_level = 5)
  ggsave(make_file("lefse_cladogram"), g, width = 15, height = 10)
  # Save table
  utils::write.csv(t_lefse$res_diff, make_file("lefse_table", "csv"), row.names = FALSE)
  
  # ------------- Random Forest -------------
  t_rf <- trans_diff$new(dataset = mt, method = "rf", group = "Group", taxa_level = "Genus")
  g1 <- t_rf$plot_diff_bar(use_number = if (is.finite(topN_abund)) 1:topN_abund else NULL) +
    theme(legend.position = "none")
  g2 <- t_rf$plot_diff_abund(select_taxa = t_rf$plot_diff_bar_taxa,
                             plot_type = "barerrorbar", add_sig = FALSE) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.border = element_blank())
  p_rf <- g1 %>% insert_right(g2)
  ggsave(make_file("rf_combined_bar_abund"), p_rf, width = 12, height = 6)
  utils::write.csv(t_rf$res_diff, make_file("rf_result", "csv"), row.names = FALSE)
  
  # ------------- Wilcoxon -------------
  t_wx <- trans_diff$new(dataset = mt, method = "wilcox", group = "Group",
                         taxa_level = "Genus", filter_thres = 0.001)
  # Keep only highly significant (***), if present
  if (!is.null(t_wx$res_diff) && "Significance" %in% names(t_wx$res_diff)) {
    t_wx$res_diff %<>% subset(Significance %in% "***")
  }
  g <- t_wx$plot_diff_abund()
  ggsave(make_file("wilcox_Significant_abundance"), g, width = 10, height = 6)
  utils::write.csv(t_wx$res_diff, make_file("wilcox_Significant_abundance", "csv"), row.names = FALSE)
  
  message("Finished: ", analysis_name, "  (group = ", group_field, ")  ->  ", out_dir)
  invisible(NULL)
}

# ---------- Prepare data ----------
ps <- normalize_metadata(ps)

# ---------- (A) BETWEEN PLANT: Corn vs Wheat ----------
run_microeco_analysis(
  ps_in = ps,
  analysis_name = "BetweenPlant_Corn_vs_Wheat",
  group_field = "Plant",
  topN_abund = topN_abund,
  topN_clado = topN_clado,
  lda_threshold = lda_threshold
)

# ---------- Build plant-specific subsets for (B) & (C) ----------
sdf_all <- as(sample_data(ps), "data.frame")

corn_ids  <- rownames(sdf_all)[sdf_all$Plant == "Corn"]
wheat_ids <- rownames(sdf_all)[sdf_all$Plant == "Wheat"]

ps_corn  <- prune_samples(corn_ids,  ps)
ps_wheat <- prune_samples(wheat_ids, ps)

# ---------- (B) WITHIN CORN: Root vs Rhizosphere ----------
run_microeco_analysis(
  ps_in = ps_corn,
  analysis_name = "WithinCorn_Root_vs_Rhizosphere",
  group_field = "Type",
  topN_abund = topN_abund,
  topN_clado = topN_clado,
  lda_threshold = lda_threshold
)

# ---------- (C) WITHIN WHEAT: Root vs Rhizosphere ----------
run_microeco_analysis(
  ps_in = ps_wheat,
  analysis_name = "WithinWheat_Root_vs_Rhizosphere",
  group_field = "Type",
  topN_abund = topN_abund,
  topN_clado = topN_clado,
  lda_threshold = lda_threshold
)

message("All analyses completed.")
