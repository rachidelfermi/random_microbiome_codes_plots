#!/usr/bin/env Rscript

## ==========================================================
## PICRUSt2 EC (unstrat, *_descrip.tsv) — single-plant ALDEx2
## Compare Root vs Rhizosphere within *plant_name* (no loops/functions)
## Outputs: CSVs + heatmaps + barplots (all tagged with plant_name)
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, tibble, readr, ggplot2
  library(phyloseq)
  library(ALDEx2)
  library(pheatmap)
})

# ------------------ 0) User inputs --------------------------
plant_name <- "Corn"   # <<< SET ME: e.g., "Corn" or "Wheat"

# ------------------ 1) Paths -------------------------------
base_dir   <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S"
ps_rds     <- file.path(base_dir, "phyloseq_obj_16s.rds")
func_table <- file.path(base_dir, "picrust/EC_pred_metagenome_unstrat_descrip.tsv")

out_root   <- file.path(base_dir, "picrust2_byPlant_Type")
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
out_dir    <- file.path(out_root, paste0("Plant_", plant_name))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------ 2) Load phyloseq -----------------------
ps <- base::readRDS(ps_rds)

# ------------------ 3) Load EC table robustly --------------
ec <- readr::read_tsv(func_table, show_col_types = FALSE)
feature_col <- names(ec)[1]                                      # "function"
sample_cols <- intersect(names(ec), phyloseq::sample_names(ps))  # columns that are actual samples

# Keep feature + real sample columns; coerce to numeric (drops 'description' implicitly)
ec2 <- ec %>%
  dplyr::select(tidyselect::all_of(c(feature_col, sample_cols))) %>%
  dplyr::mutate(dplyr::across(-tidyselect::all_of(feature_col),
                              ~ suppressWarnings(as.numeric(.))))

# Matrix (features x samples)
abund_mat <- ec2 %>%
  tibble::column_to_rownames(feature_col) %>%
  as.matrix()
abund_mat[is.na(abund_mat)] <- 0

# Align phyloseq to EC table
common <- intersect(colnames(abund_mat), phyloseq::sample_names(ps))
if (length(common) == 0) stop("No overlapping sample IDs between EC table and phyloseq object.")
abund_mat <- abund_mat[, common, drop = FALSE]
ps        <- phyloseq::prune_samples(common, ps)

# ------------------ 4) Metadata cleanup AFTER alignment ----
sd <- phyloseq::sample_data(ps) %>% as.data.frame()

# Infer Type from sample IDs if missing/incorrect (Rxx -> Root, Sxx -> Rhizosphere)
sid <- rownames(sd)
type_from_id <- ifelse(grepl("^R\\d+", sid), "Root",
                       ifelse(grepl("^S\\d+", sid), "Rhizosphere", NA_character_))

sd$Type <- as.character(sd$Type)
bad_or_na <- is.na(sd$Type) | !(tolower(sd$Type) %in% c("root","rhizosphere"))
sd$Type[bad_or_na] <- type_from_id[bad_or_na]

# Standardize Type labels
sd$Type <- tolower(sd$Type)
sd$Type <- dplyr::recode(sd$Type,
                         "roots"="root","rhizo"="rhizosphere",
                         "rhizophere"="rhizosphere","rhisopehere"="rhizosphere")
sd$Type <- tools::toTitleCase(sd$Type)  # "Root","Rhizosphere"

# Standardize Plant; if only one plant present, fill NAs with it
sd$Plant <- as.character(sd$Plant)
sd$Plant[!is.na(sd$Plant)] <- tools::toTitleCase(sd$Plant[!is.na(sd$Plant)])
present_plants <- unique(na.omit(sd$Plant))
if (length(present_plants) == 1) {
  sd$Plant[is.na(sd$Plant)] <- present_plants
}

phyloseq::sample_data(ps) <- phyloseq::sample_data(sd)

# Keep only Root/Rhizosphere samples globally
ps <- phyloseq::subset_samples(ps, Type %in% c("Root","Rhizosphere"))
ps <- phyloseq::prune_samples(phyloseq::sample_sums(ps) > 0, ps)

cat("\nAfter metadata fix & filtering (global):\n")
print(table(Plant = phyloseq::sample_data(ps)$Plant, Type = phyloseq::sample_data(ps)$Type))

# ------------------ 5) Subset to *plant_name* ---------------
md_all <- phyloseq::sample_data(ps) %>% as.data.frame()
keep_vec <- with(md_all, Plant == plant_name & Type %in% c("Root","Rhizosphere"))
names(keep_vec) <- rownames(md_all)

ps_p <- phyloseq::prune_samples(keep_vec, ps)                          # prune samples by plant_name
ps_p <- phyloseq::prune_samples(phyloseq::sample_sums(ps_p) > 0, ps_p) # drop empty samples


# Quick check: must have both Types
md <- phyloseq::sample_data(ps_p)
md <- base::as.data.frame(md, stringsAsFactors = FALSE, check.names = FALSE)
md <- tibble::as_tibble(md, rownames = "SampleID")

if (nrow(md) == 0) stop(paste0("No samples found for Plant = ", plant_name, "."))
md$Type <- factor(md$Type, levels = c("Root","Rhizosphere"))

cat("\nSamples for plant_name = ", plant_name, ":\n", sep = "")
print(table(md$Type))

if (any(table(md$Type) == 0)) {
  stop(paste0("Plant ", plant_name, " is missing one of the Types (Root/Rhizosphere). Cannot run ALDEx2."))
}

# ------------------ 6) Extract EC matrix for these samples --
samp_ids <- md$SampleID
## --- make counts a numeric matrix (rows=features, cols=samples) ---
X <- abund_mat[, samp_ids, drop = FALSE]
X <- as.matrix(X)                     # ensure matrix
storage.mode(X) <- "double"
X[!is.finite(X)] <- 0
X_round <- round(X)                   # numeric

## --- make conds a simple character vector in the same order ---
conds <- as.character(md$Type)        # NOT a factor
names(conds) <- md$SampleID

## --- align columns of X_round with conds names (paranoia check) ---
stopifnot(identical(colnames(X_round), names(conds)))

## --- now run ALDEx2 ---
aldex_clr <- ALDEx2::aldex.clr(
  reads      = X_round,
  conds      = conds,
  mc.samples = 128,
  verbose    = FALSE
)
aldex_res <- ALDEx2::aldex.ttest(aldex_clr, paired.test = FALSE)
aldex_eff <- ALDEx2::aldex.effect(aldex_clr)


df <- aldex_res %>%
  tibble::rownames_to_column("feature") %>%
  dplyr::transmute(feature,
                   method   = "ALDEx2_Wilcoxon rank test",
                   group1   = levels(md$Type)[1],
                   group2   = levels(md$Type)[2],
                   p_values = wi.ep) %>%
  dplyr::left_join(aldex_eff %>% tibble::rownames_to_column("feature") %>%
                     dplyr::select(feature, effect),
                   by = "feature") %>%
  dplyr::mutate(p_adjust = p.adjust(p_values, method = "fdr")) %>%
  dplyr::arrange(p_adjust)

# Save full results
full_csv <- file.path(out_dir, paste0("ALDEx2_full_results_", plant_name, ".csv"))
utils::write.csv(df, full_csv, row.names = FALSE)

# Significant results
sig <- dplyr::filter(df, p_adjust < 0.005)
sig_csv <- file.path(out_dir, paste0("ALDEx2_significant_", plant_name, ".csv"))
utils::write.csv(sig, sig_csv, row.names = FALSE)

if (nrow(sig) == 0) {
  message("No significant features for ", plant_name, " at FDR < 0.005. Stopping before plots.")
  quit(save = "no")
}

# ------------------ 8) Relative abundance tables ------------
A <- X[sig$feature, , drop = FALSE]
relA <- sweep(A, 2, colSums(A), "/")
relA[!is.finite(relA)] <- 0

disp <- relA %>% as.data.frame() %>%
  tibble::rownames_to_column("feature") %>%
  dplyr::left_join(sig %>% dplyr::select(feature, p_adjust, effect), by = "feature")
rownames(disp) <- disp$feature

merged_csv <- file.path(out_dir, paste0("merged_abundance_table_", plant_name, ".csv"))
utils::write.csv(disp, merged_csv, row.names = TRUE)

# ------------------ 9) Heatmaps -----------------------------
ann_col <- md %>% dplyr::select(SampleID, Type) %>% tibble::column_to_rownames("SampleID")
ann_col <- ann_col[intersect(rownames(ann_col), colnames(relA)), , drop = FALSE]
relA    <- relA[, rownames(ann_col), drop = FALSE]

ann_row <- disp[rownames(relA), c("p_adjust","effect"), drop = FALSE]

# Quick heatmap
p_quick <- pheatmap::pheatmap(relA, scale = "row",
                              clustering_method = "complete",
                              annotation_col = ann_col,
                              border_color = NA)

ggplot2::ggsave(file.path(out_dir, paste0("quick_heatmap_", plant_name, ".tiff")),
                p_quick$gtable, dpi = 300, width = 10, height = 8)
ggplot2::ggsave(file.path(out_dir, paste0("quick_heatmap_", plant_name, ".pdf")),
                p_quick$gtable, width = 10, height = 8)

# Annotated heatmap
ann_colors <- list(Type = c("Root" = "#E69F00", "Rhizosphere" = "#56B4E9"))
p_ann <- pheatmap::pheatmap(relA, scale = "row",
                            color = colorRampPalette(c("blue","white","red"))(100),
                            annotation_col = ann_col,
                            annotation_row = ann_row,
                            annotation_colors = ann_colors,
                            cluster_rows = FALSE, cluster_cols = FALSE,
                            border_color = NA)

ggplot2::ggsave(file.path(out_dir, paste0("annotated_heatmap_", plant_name, ".tiff")),
                p_ann$gtable, dpi = 300, width = 12, height = 10)
ggplot2::ggsave(file.path(out_dir, paste0("annotated_heatmap_", plant_name, ".pdf")),
                p_ann$gtable, width = 12, height = 10)

# ------------------ 10) Effect-size barplot -----------------
disp$Level_for_plot <- factor(rownames(disp), levels = rownames(disp))
bar <- disp %>%
  dplyr::mutate(Group = ifelse(effect > 0, "Root", "Rhizosphere")) %>%
  dplyr::filter(abs(effect) > 3) %>%
  ggplot2::ggplot(ggplot2::aes(x = effect, y = Level_for_plot, fill = Group)) +
  ggplot2::geom_col() +
  ggplot2::scale_x_continuous(limits = c(-7,7), breaks = seq(-7,7,2)) +
  ggplot2::labs(y = NULL, x = "Effect size (ALDEx2)") +
  ggplot2::theme_classic()

ggplot2::ggsave(file.path(out_dir, paste0("effect_size_barplot_", plant_name, ".tiff")),
                bar, dpi = 300, width = 10, height = 8)
ggplot2::ggsave(file.path(out_dir, paste0("effect_size_barplot_", plant_name, ".pdf")),
                bar, width = 10, height = 8)

# ------------------ 11) Top 30 table ------------------------
top30 <- df %>% dplyr::arrange(p_adjust) %>% utils::head(30)
utils::write.csv(top30, file.path(out_dir, paste0("top30_", plant_name, ".csv")), row.names = FALSE)

message("\nDone for plant_name = ", plant_name, ". Results in: ", out_dir)
