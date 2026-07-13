#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(RColorBrewer)
  library(reshape2)
  library(microeco)
  library(ggtree)
  library(fs)
  library(ggClusterNet)
  library(dplyr)
  library(tibble)
  library(grid)   # unit()
  library(ggh4x)  # facet_nested for spanning strip headers
})

# ================ User inputs =================
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"
plants <- c("Corn")   # set to c("Corn","Wheat") to run both
ntaxa_show <- 40
taxrank_use <- "Genus"
dpi_use <- 300

# Optional preferred ordering (robust to Roots/Root variants)
type_pref_sets <- list(c("Roots","Rhizosphere"), c("Root","Rhizosphere"))
treat_order <- c("T1","T2","T3","T4","T5")

# ============== helpers =======================
fix_mt_factors <- function(mt, type_order, treat_order) {
  st <- as.data.frame(mt$sample_table)  # keep rownames (sample IDs)
  if ("Type" %in% names(st)) {
    st$Type <- factor(as.character(st$Type),
                      levels = if (all(type_order %in% unique(st$Type))) type_order else unique(st$Type))
  }
  if ("Treatment" %in% names(st)) {
    st$Treatment <- factor(as.character(st$Treatment),
                           levels = if (all(treat_order %in% unique(st$Treatment))) treat_order else unique(st$Treatment))
  }
  mt$sample_table <- st
  mt
}

save_heat <- function(mt, facet_by, outfile,
                      ntaxa = ntaxa_show, taxrank = taxrank_use,
                      width = 9, height = 6, dpi = dpi_use) {
  t1 <- trans_abund$new(dataset = mt, taxrank = taxrank, ntaxa = ntaxa)
  p  <- t1$plot_heatmap(
    facet = facet_by,
    xtext_keep = FALSE,
    withmargin = FALSE,
    plot_breaks = c(0.01, 0.1, 1, 10)
  ) + theme(axis.text.y = element_text(face = "italic"))
  ggsave(outfile, p, width = width, height = height, dpi = dpi, device = "jpg")
  message("Saved: ", outfile)
}

# Two-row header ABOVE (Type spanning T1–T5, then Treatment) using ggh4x
save_nested_header_heat <- function(mt, outfile,
                                    ntaxa = ntaxa_show, taxrank = taxrank_use,
                                    width = 11, height = 6.5, dpi = dpi_use) {
  t1 <- trans_abund$new(dataset = mt, taxrank = taxrank, ntaxa = ntaxa)
  p  <- t1$plot_heatmap(
    facet = "Treatment",   # temporary; we’ll override with facet_nested
    xtext_keep = FALSE,
    withmargin = FALSE,
    plot_breaks = c(0.01, 0.1, 1, 10)
  ) + theme(axis.text.y = element_text(face = "italic"))
  
  # enforce sample order left→right: Type → Treatment
  st <- as.data.frame(mt$sample_table)
  sample_order <- rownames(st)[order(st$Type, st$Treatment, rownames(st))]
  samp_col <- if ("sample" %in% names(p$data)) "sample" else if ("Sample" %in% names(p$data)) "Sample" else NA_character_
  if (!is.na(samp_col)) {
    sample_order_use <- intersect(sample_order, unique(as.character(p$data[[samp_col]])))
    p$data[[samp_col]] <- factor(as.character(p$data[[samp_col]]), levels = sample_order_use)
  }
  if ("Type" %in% names(p$data))      p$data$Type      <- factor(as.character(p$data$Type),      levels = levels(st$Type))
  if ("Treatment" %in% names(p$data)) p$data$Treatment <- factor(as.character(p$data$Treatment), levels = levels(st$Treatment))
  
  p2 <- p +
    ggh4x::facet_nested(                         # <<< spanning strip for Type
      cols   = vars(Type, Treatment),
      scales = "free_x",
      space  = "free_x"
    ) +
    theme(
      strip.placement     = "outside",           # strips ABOVE
      strip.background.x  = element_rect(fill = "grey95", colour = NA),
      strip.text.x        = element_text(size = 10, face = "bold")
    )
  print(p2)
  ggsave(outfile, p2, width = width, height = height, dpi = dpi, device = "jpg")
  message("Saved: ", outfile)
}

# ============== main ==========================
setwd(path)

for (method in plants) {
  out_root <- file.path(path, "result_and_plot", "heatmap_boplot",
                        paste0("heatmap_microeco_", method))
  dir_create(out_root)
  
  ps <- base::readRDS("phyloseq_obj_its.rds")
  ps <- prune_samples(sample_sums(ps) > 10, ps)
  ps <- subset_samples(ps, Plant == method)
  sample_data(ps)$Group <- sample_data(ps)$Type
  
  # pick sensible Type order present for this plant
  type_vals <- unique(as.character(sample_data(ps)$Type))
  type_order <- type_vals
  for (cand in type_pref_sets) {
    if (all(cand %in% type_vals)) { type_order <- cand; break }
  }
  
  # -------- Layer 1: BETWEEN TYPE (all samples of this plant) --------
  mt_all <- file2meco::phyloseq2meco(ps) |> fix_mt_factors(type_order, treat_order)
  
  # simple by-Type facet
  out_byType <- file.path(out_root, sprintf("GenusTop%d_Heatmap_byType_%s.jpg", ntaxa_show, method))
  save_heat(mt_all, facet_by = "Type", outfile = out_byType)
  
  # nested header: Type (spanning) then Treatment (both ABOVE)
  out_nested <- file.path(out_root, sprintf("GenusTop%d_Heatmap_Type_then_Treatment_%s_nested.jpg",
                                            ntaxa_show, method))
  save_nested_header_heat(mt_all, outfile = out_nested)
  
  # -------- Layer 2: PER TYPE subset → BETWEEN TREATMENT -----------
  types_present <- levels(as.data.frame(mt_all$sample_table)$Type)
  types_present <- types_present[!is.na(types_present)]
  
  for (ty in types_present) {
    ps_ty <- subset_samples(ps, Type == ty)
    if (nsamples(ps_ty) == 0) next
    
    mt_ty <- file2meco::phyloseq2meco(ps_ty) |> fix_mt_factors(type_order, treat_order)
    
    out_dir <- file.path(out_root, paste0("Type_", gsub("[^A-Za-z0-9]+", "_", ty)))
    dir_create(out_dir)
    
    out_byTrt <- file.path(out_dir,
                           sprintf("GenusTop%d_Heatmap_%s_Type-%s_byTreatment.jpg",
                                   ntaxa_show, method, gsub("[^A-Za-z0-9]+", "_", ty)))
    save_heat(mt_ty, facet_by = "Treatment", outfile = out_byTrt)
  }
}

# ===== Notes =====
# - To run Wheat too, set: plants <- c("Corn","Wheat")
# - Outputs:
#   * GenusTop40_Heatmap_byType_<Plant>.jpg
#   * GenusTop40_Heatmap_Type_then_Treatment_<Plant>_nested.jpg  (spanning strip)
#   * Type_<Type>/GenusTop40_Heatmap_<Plant>_Type-<Type>_byTreatment.jpg
