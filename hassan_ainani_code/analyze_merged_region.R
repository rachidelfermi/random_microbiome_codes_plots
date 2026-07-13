#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(readr)
  library(tibble)
  library(vegan)
  library(ANCOMBC)
  library(ggplot2)
  library(broom)
  library(tidyr)
  library(purrr)
})

# ---- Paths ----
base_dir <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
setwd(base_dir)
in_rds   <- file.path(base_dir, "physeq_obj_PRK.rds")
out_dir  <- file.path(base_dir, "routeA_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
audit_dir <- file.path(out_dir, "audit"); dir.create(audit_dir, showWarnings = FALSE)

log_msg <- function(...) cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), sprintf(...), "\n")

# ---- Load merged phyloseq ----
if (!file.exists(in_rds)) stop(sprintf("Merged phyloseq not found: %s", in_rds))
ps <- readRDS(in_rds)
log_msg("Loaded merged phyloseq: %d samples, %d taxa.", nsamples(ps), ntaxa(ps))

# ---- Metadata QC ----
sd <- as.data.frame(sample_data(ps))
sd$SampleID <- rownames(sd)
rownames(sd) <- sd$SampleID
sample_data(ps)$SampleID <- sd$SampleID

need <- c("SampleID","Origin","Condition","Project","Country","Region")
miss <- setdiff(need, colnames(sd))
if (length(miss) > 0) {
  warn_msg <- paste("Sample data missing columns:", paste(miss, collapse = ", "))
  write_lines(warn_msg, file.path(audit_dir, "missing_metadata_columns.txt"))
  print(warn_msg)
}
if (any(is.na(sd$Region))) {
  msg <- "Some samples have NA in Region. Please complete metadata."
  write_lines(msg, file.path(audit_dir, "region_na_warning.txt"))
  print(msg)
}

qc_tbl <- tibble(n_samples = nsamples(ps), n_taxa = ntaxa(ps))
write_tsv(qc_tbl, file.path(out_dir, "00_qc_summary.tsv"))
write_tsv(sd, file.path(out_dir, "00_sample_metadata_used.tsv"))

# ---- Check NA/NAN in OTU table ----
mat_ps <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) mat_ps <- t(mat_ps)
na_in_ps  <- sum(is.na(mat_ps))
nan_in_ps <- sum(is.nan(mat_ps))
write_lines(paste("NA in original ps otu_table:", na_in_ps), file.path(audit_dir, "counts_na_in_original_ps.txt"))
write_lines(paste("NaN in original ps otu_table:", nan_in_ps), file.path(audit_dir, "counts_nan_in_original_ps.txt"))

# ---- Filter ultra-rare taxa ----
tax_min_preval <- 0.0005
otu_mat <- mat_ps
prev <- rowSums(otu_mat > 0) / ncol(otu_mat)
keep_taxa <- rownames(otu_mat)[prev >= tax_min_preval]
psf <- prune_taxa(keep_taxa, ps)
log_msg("Filtered taxa by prevalence >= %.3f: %d → %d taxa.", tax_min_preval, ntaxa(ps), ntaxa(psf))

# ---- Audit sample sums ----
ss_before <- data.frame(SampleID = sample_names(ps), sample_sum = sample_sums(ps))
ss_after  <- data.frame(SampleID = sample_names(psf), sample_sum = sample_sums(psf))
write_tsv(ss_before, file.path(audit_dir, "sample_sums_before_filter.tsv"))
write_tsv(ss_after, file.path(audit_dir, "sample_sums_after_filter.tsv"))

# ---- Remove zero-sum samples ----
zero_after <- ss_after$SampleID[ss_after$sample_sum == 0]
write_tsv(data.frame(SampleID = zero_after), file.path(audit_dir, "zero_sum_samples_after_filter.tsv"))
psf_nz <- prune_samples(sample_sums(psf) > 0, psf)
sd_nz  <- sd[match(sample_names(psf_nz), sd$SampleID), , drop = FALSE]
rownames(sd_nz) <- sd_nz$SampleID

# ======================================================================
# REGION × CONDITION × PROJECT SUMMARY
# ======================================================================
log_msg("Summarizing sample distribution by Region, Condition, and Project ...")

sd_df <- as(sample_data(psf_nz), "data.frame")
sd_df$Region    <- as.character(sd_df$Region)
sd_df$Condition <- as.character(sd_df$Condition)
sd_df$Project   <- as.character(sd_df$Project)

region_condition_summary <- sd_df %>%
  count(Region, Condition) %>%
  pivot_wider(names_from = Condition, values_from = n, values_fill = 0) %>%
  arrange(Region)

region_projects <- sd_df %>%
  group_by(Region) %>%
  summarise(n_projects = n_distinct(Project),
            projects = paste(unique(Project), collapse = ", "),
            .groups = "drop")

region_condition_summary <- left_join(region_condition_summary, region_projects, by = "Region") %>%
  mutate(total_samples = rowSums(across(where(is.numeric))),
         pd_percent = round((Pd / total_samples) * 100, 1),
         balanced = if_else(Control > 0 & Pd > 0, TRUE, FALSE))

out_csv <- file.path(out_dir, "region_condition_project_summary_from_ps.csv")
write_csv(region_condition_summary, out_csv)
log_msg("✅ Saved region-condition-project summary: %s", out_csv)
print(region_condition_summary, n = Inf)

# ======================================================================
# TAXA RICHNESS + ALPHA + BETA + ANCOM-BC2
# ======================================================================
# ======================================================================
#          TAXA RICHNESS PER PROJECT → COUNTRY × CONDITION
# ======================================================================

log_msg("Computing taxa richness per Project × Country × Condition ...")

# ---- OTU table (matrix to data.frame)
otu <- as.data.frame(otu_table(psf_nz))
if (taxa_are_rows(psf_nz)) otu <- t(otu)
otu <- as.data.frame(otu)   # ensure plain data.frame
otu$SampleID <- rownames(otu)

# ---- Sample metadata (force sample_data → data.frame)
meta <- as(sample_data(psf_nz), "data.frame")

# Add SampleID column only if not already present
if (!"SampleID" %in% colnames(meta)) {
  meta <- tibble::rownames_to_column(meta, "SampleID")
}

# Select relevant columns
meta <- meta %>%
  dplyr::select(SampleID, Project, Country, Condition)

# ---- Join OTU table and metadata
dat <- dplyr::left_join(meta, otu, by = "SampleID")

# ---- Compute per-sample richness (# of taxa > 0)
tax_cols <- setdiff(colnames(dat), c("SampleID","Project","Country","Condition"))
dat$Richness <- rowSums(dat[, tax_cols] > 0)

# ---- Nested summary per Project → Country × Condition
nested_summary <- dat %>%
  dplyr::group_by(Project, Country, Condition) %>%
  dplyr::summarise(
    n_samples = n(),
    mean_richness = mean(Richness),
    sd_richness = sd(Richness),
    .groups = "drop"
  )

# ---- Grand summary per Project
project_summary <- dat %>%
  dplyr::group_by(Project) %>%
  dplyr::summarise(
    n_samples = n(),
    mean_richness = mean(Richness),
    sd_richness = sd(Richness),
    .groups = "drop"
  ) %>%
  dplyr::mutate(Country = "ALL", Condition = "ALL")

# ---- Combine both summaries
final_summary <- dplyr::bind_rows(nested_summary, project_summary) %>%
  dplyr::arrange(Project, Country, Condition)

# ---- Save CSV
out_csv <- file.path(out_dir, "taxa_richness_nested_per_project_country_condition.csv")
readr::write_csv(final_summary, out_csv)

log_msg("✅ Saved nested + project-level richness summary: %s", out_csv)


# ---- Alpha Diversity ----
alph <- estimate_richness(psf_nz, measures = c("Observed","Shannon","Simpson","InvSimpson","Chao1","ACE")) %>%
  rownames_to_column("SampleID") %>%
  mutate(Pielou = if_else(Observed > 1, Shannon / log(Observed), NA_real_)) %>%
  left_join(sd_nz, by = "SampleID")

write_tsv(alph, file.path(out_dir, "01_alpha_diversity.tsv"))

# ---- PERMANOVA (Bray–Curtis) ----
log_msg("Running PERMANOVA (Bray–Curtis)...")
safe_rel <- function(x) { s <- sum(x); if (s == 0) return(x*0); x/s }
ps_rel <- transform_sample_counts(psf_nz, safe_rel)
mat_rel <- as(otu_table(ps_rel), "matrix"); if (taxa_are_rows(ps_rel)) mat_rel <- t(mat_rel)
sd_sub <- as(sd_nz[rownames(mat_rel), , drop = FALSE], "data.frame")
sd_sub$Condition <- droplevels(factor(sd_sub$Condition))
sd_sub$Region <- droplevels(factor(sd_sub$Region))
bray <- vegdist(mat_rel, method = "bray")
adon_int <- adonis2(bray ~ Condition * Region, data = sd_sub, permutations = 999)
capture.output(adon_int, file = file.path(out_dir, "02_permanova_bray_interaction.txt"))
interaction_p <- if ("Condition:Region" %in% rownames(adon_int)) adon_int["Condition:Region","Pr(>F)"] else NA
log_msg("PERMANOVA Condition×Region p = %.4f", interaction_p)

# ---- PCoA plot ----
ord <- cmdscale(bray, k = 2)
ord_df <- as.data.frame(ord) %>% rownames_to_column("SampleID") %>% left_join(sd_sub, by="SampleID")
p <- ggplot(ord_df, aes(V1, V2, color=Region, shape=Condition)) +
  geom_point(size=2.5, alpha=0.7) +
  labs(x="PCoA1", y="PCoA2", title="PCoA (Bray–Curtis) — Region vs Condition") +
  theme_bw(base_size=13) + theme(panel.grid=element_blank())
ggsave(file.path(out_dir, "02_pcoa_bray_region_condition.png"), p, width=7, height=5, dpi=300)

# ---- ANCOM-BC2 ----
log_msg("Running ANCOM-BC2 ...")
sample_data(psf_nz)$Condition <- droplevels(factor(sample_data(psf_nz)$Condition))
sample_data(psf_nz)$Region <- droplevels(factor(sample_data(psf_nz)$Region))
res <- ANCOMBC::ancombc2(data=psf_nz, tax_level="Genus", fix_formula="Condition + Region",
                         p_adj_method="BH", lib_cut=0, struc_zero=FALSE, verbose=FALSE)
if (!is.null(res$res)) write_tsv(res$res, file.path(out_dir, "03_ancombc2_results.tsv"))
log_msg("✅ Full analysis complete. Results in %s", out_dir)
