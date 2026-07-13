#!/usr/bin/env Rscript

## ==========================================================
## PICRUSt2 MetaCyc (unstrat, *_descrip.tsv) — single-plant ALDEx2
## Compare Root vs Rhizosphere within *plant_name* (no loops/functions)
## Outputs: CSVs + ComplexHeatmap + effect-size barplot
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)      # dplyr, tibble, readr, ggplot2
  library(phyloseq)
  library(ALDEx2)
  library(ComplexHeatmap) # robust heatmaps
  library(circlize)       # colorRamp2 for ComplexHeatmap
})

## ------------------ 0) User inputs --------------------------
plant_name <- "Wheat"   # <<< SET ME (must match your metadata Plant)
# If you want to use the uploaded file directly, you can set:
# metacyc_tsv <- "/mnt/data/METACYC_path_abun_unstrat_descrip.tsv"

## ------------------ 1) Paths -------------------------------
base_dir   <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S"
ps_rds     <- file.path(base_dir, "phyloseq_obj_16s.rds")
metacyc_tsv <- file.path("/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S/wheat_picsrust", "METACYC_path_abun_unstrat_descrip.tsv")  # adjust if needed

out_root <- file.path(base_dir, "picrust2_byPlant_Type")
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
out_dir  <- file.path(out_root, paste0("Plant_", plant_name, "_METACYC_CHM"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ------------------ 2) Load phyloseq -----------------------
ps <- base::readRDS(ps_rds)

## ------------------ 3) Load MetaCyc table robustly ----------
# Expect col1 = pathway ID, col2 = description, then sample columns
mc <- readr::read_tsv(metacyc_tsv, show_col_types = FALSE)

feat_col    <- names(mc)[1]  # pathway ID
descr_col   <- names(mc)[2]  # human-readable name
sample_cols <- intersect(names(mc), phyloseq::sample_names(ps))

# keep (ID, description, samples) and force samples numeric
mc2 <- mc %>%
  dplyr::select(tidyselect::all_of(c(feat_col, descr_col, sample_cols))) %>%
  dplyr::mutate(dplyr::across(tidyselect::all_of(sample_cols),
                              ~ suppressWarnings(as.numeric(.))))

# build matrix features x samples and a description lookup
path_desc <- mc2[[descr_col]]; names(path_desc) <- mc2[[feat_col]]

abund_mat <- mc2 %>%
  dplyr::select(tidyselect::all_of(sample_cols)) %>%
  as.matrix()
rownames(abund_mat) <- mc2[[feat_col]]
abund_mat[is.na(abund_mat)] <- 0

# Align with phyloseq
common <- intersect(colnames(abund_mat), phyloseq::sample_names(ps))
if (length(common) == 0) stop("No overlapping sample IDs between MetaCyc table and phyloseq object.")
abund_mat <- abund_mat[, common, drop = FALSE]
ps        <- phyloseq::prune_samples(common, ps)

## ------------------ 4) Metadata cleanup (after alignment) ---
sd <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE, check.names = FALSE)

# Derive Type from sample IDs if missing: R..=Root, S..=Rhizosphere
rn <- rownames(sd)
type_from_id <- ifelse(grepl("^R\\d+", rn), "Root",
                       ifelse(grepl("^S\\d+", rn), "Rhizosphere", NA_character_))

sd$Type <- as.character(sd$Type)
bad_or_na <- is.na(sd$Type) | !(tolower(sd$Type) %in% c("root","rhizosphere"))
sd$Type[bad_or_na] <- type_from_id[bad_or_na]
sd$Type <- tolower(sd$Type)
sd$Type <- dplyr::recode(sd$Type,
                         "roots"="root","rhizo"="rhizosphere",
                         "rhizophere"="rhizosphere","rhisopehere"="rhizosphere")
sd$Type <- tools::toTitleCase(sd$Type)  # "Root","Rhizosphere"

# Normalize Plant
sd$Plant <- as.character(sd$Plant)
sd$Plant[!is.na(sd$Plant)] <- tools::toTitleCase(sd$Plant[!is.na(sd$Plant)])

phyloseq::sample_data(ps) <- phyloseq::sample_data(sd)

# Keep only Root/Rhizosphere globally
ps <- phyloseq::subset_samples(ps, Type %in% c("Root","Rhizosphere"))
ps <- phyloseq::prune_samples(phyloseq::sample_sums(ps) > 0, ps)

cat("\nAfter metadata fix (global):\n")
print(table(Plant = phyloseq::sample_data(ps)$Plant, Type = phyloseq::sample_data(ps)$Type))

## ------------------ 5) Subset to plant_name -----------------
md_all <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE, check.names = FALSE)
keep_vec <- with(md_all, Plant == plant_name & Type %in% c("Root","Rhizosphere"))
names(keep_vec) <- rownames(md_all)

ps_p <- phyloseq::prune_samples(keep_vec, ps)
ps_p <- phyloseq::prune_samples(phyloseq::sample_sums(ps_p) > 0, ps_p)

# Build md robustly
md <- as.data.frame(phyloseq::sample_data(ps_p), stringsAsFactors = FALSE, check.names = FALSE)
md$SampleID <- rownames(md)
if (nrow(md) == 0) stop(paste0("No samples found for Plant = ", plant_name, "."))

cat("\nSamples for plant_name = ", plant_name, ":\n", sep = "")
print(table(md$Type))
if (!all(c("Root","Rhizosphere") %in% md$Type)) {
  stop(paste0("Plant ", plant_name, " is missing one of the Types; cannot run ALDEx2."))
}
md$Type <- factor(md$Type, levels = c("Root","Rhizosphere"))

## ------------------ 6) Extract MetaCyc pathways for samples --
samp_ids <- md$SampleID
X <- abund_mat[, samp_ids, drop = FALSE]
X <- as.matrix(X); storage.mode(X) <- "double"
X[!is.finite(X)] <- 0

# prune zero-sum pathways for this subset
keep_path <- rowSums(X) > 0
X <- X[keep_path, , drop = FALSE]
path_desc <- path_desc[rownames(X)]

## ------------------ 7) ALDEx2 on MetaCyc pathways ----------
X_round <- round(X)
conds   <- as.character(md$Type); names(conds) <- md$SampleID
stopifnot(identical(colnames(X_round), names(conds)))

aldex_clr <- ALDEx2::aldex.clr(reads = X_round, conds = conds, mc.samples = 128, verbose = FALSE)
aldex_res <- ALDEx2::aldex.ttest(aldex_clr, paired.test = FALSE)
aldex_eff <- ALDEx2::aldex.effect(aldex_clr)

df <- aldex_res %>%
  tibble::rownames_to_column("pathway_id") %>%
  dplyr::transmute(pathway_id,
                   method   = "ALDEx2_Wilcoxon rank test",
                   group1   = "Root", group2 = "Rhizosphere",
                   p_values = wi.ep) %>%
  dplyr::left_join(aldex_eff %>%
                     tibble::rownames_to_column("pathway_id") %>%
                     dplyr::select(pathway_id, effect),
                   by = "pathway_id") %>%
  dplyr::mutate(p_adjust = p.adjust(p_values, method = "fdr")) %>%
  dplyr::arrange(p_adjust)

utils::write.csv(df, file.path(out_dir, paste0("ALDEx2_metacyc_full_", plant_name, ".csv")), row.names = FALSE)

sig <- dplyr::filter(df, p_adjust < 0.05)
utils::write.csv(sig, file.path(out_dir, paste0("ALDEx2_metacyc_significant_", plant_name, ".csv")), row.names = FALSE)

## ------------------ 8) Build plotting matrix ----------------
# Choose features to display: top-N by FDR (use significant if present)
ann_input <- if (nrow(sig) > 0) sig else df
N <- min(30, nrow(ann_input))
top_ids <- ann_input$pathway_id[seq_len(N)]

X_top <- X[top_ids, , drop = FALSE]
X_top <- as.matrix(X_top); storage.mode(X_top) <- "double"
X_top[!is.finite(X_top)] <- 0

# Column-wise relative abundance
cs <- colSums(X_top, na.rm = TRUE); cs[cs == 0] <- 1
relA <- sweep(X_top, 2, cs, "/")
relA <- as.matrix(relA); storage.mode(relA) <- "double"

# Row labels: "description [pathway_id]"
row_labels <- path_desc[rownames(relA)]
row_labels[is.na(row_labels)] <- rownames(relA)
rownames(relA) <- paste0(row_labels, " [", rownames(relA), "]")

# Column annotation (Type + Treatment)
ann_col <- as.data.frame(md[, c("SampleID","Type","Treatment"), drop = FALSE],
                         stringsAsFactors = FALSE, check.names = FALSE)
rownames(ann_col) <- ann_col$SampleID
ann_col <- ann_col[colnames(relA), , drop = FALSE]
ann_col$Treatment <- as.character(ann_col$Treatment)

# Order columns Root first, then Treatment
ord <- order(ann_col$Type, ann_col$Treatment, rownames(ann_col))
relA    <- relA[, ord, drop = FALSE]
ann_col <- ann_col[ord, , drop = FALSE]

# Drop zero-variance rows (avoid scaling -> NA)
keep_rows <- apply(relA, 1, function(z) sd(z, na.rm = TRUE) > 0)
relA2 <- relA[keep_rows, , drop = FALSE]

# Manual z-score by row (like pheatmap scale="row")
mat_scaled <- t(scale(t(relA2), center = TRUE, scale = TRUE))
mat_scaled[!is.finite(mat_scaled)] <- 0

## ------------------ 9) ComplexHeatmap plot ------------------
# Column annotation
ha <- HeatmapAnnotation(
  Type      = ann_col$Type,
  Treatment = ann_col$Treatment,
  col = list(
    Type = c("Root" = "#E69F00", "Rhizosphere" = "#56B4E9")
    # Treatment colors optional; will auto-pick if not provided
  ),
  annotation_name_side = "left"
)

# Continuous color mapping (blue-white-red) over observed range
rng <- range(mat_scaled, finite = TRUE)
if (diff(rng) < .Machine$double.eps) rng <- c(rng[1]-1e-6, rng[2]+1e-6)
col_fun <- circlize::colorRamp2(c(rng[1], 0, rng[2]), c("blue","white","red"))

ht <- Heatmap(
  mat_scaled,
  name = "z",
  col = col_fun,
  cluster_columns = FALSE,     # mimic tutorial (no col clustering)
  top_annotation = ha,
  border = FALSE,
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 7)
)

pdf(file.path(out_dir, paste0("heatmap_metacyc_top", N, "_", plant_name, ".pdf")), width = 12, height = 10)
draw(ht)
dev.off()

png(file.path(out_dir, paste0("heatmap_metacyc_top", N, "_", plant_name, ".png")), width = 2400, height = 2000, res = 200)
draw(ht)
dev.off()

## ------------------ 10) Effect-size barplot -----------------
disp <- ann_input %>%
  dplyr::slice_head(n = N) %>%
  dplyr::mutate(name = path_desc[pathway_id],
                name = ifelse(is.na(name), pathway_id, name),
                name = paste0(name, " [", pathway_id, "]"),
                Group = ifelse(effect > 0, "Root", "Rhizosphere")) %>%
  dplyr::arrange(effect) %>%
  dplyr::mutate(name = factor(name, levels = name))

p_bar <- ggplot2::ggplot(disp, ggplot2::aes(x = effect, y = name, fill = Group)) +
  ggplot2::geom_col() +
  ggplot2::labs(x = "Effect size (ALDEx2)", y = NULL) +
  ggplot2::theme_classic()

ggplot2::ggsave(file.path(out_dir, paste0("effect_size_barplot_metacyc_top", N, "_", plant_name, ".tiff")),
                p_bar, dpi = 300, width = 11, height = 8)
ggplot2::ggsave(file.path(out_dir, paste0("effect_size_barplot_metacyc_top", N, "_", plant_name, ".pdf")),
                p_bar, width = 11, height = 8)

message("\nDone for plant_name = ", plant_name, ". Results in: ", out_dir)

