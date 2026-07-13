#!/usr/bin/env Rscript

# =========================
# Core microbiome (Genus) workflow — NO "Others"; ordered stacks & legend
# =========================

suppressPackageStartupMessages({
  library(fs)
  library(tibble)
  library(stringr)
  library(phyloseq)
  library(microbiome)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(eulerr)
  library(grDevices)
})

# -------- Paths & input --------
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/16S"
setwd(path)
ps <- base::readRDS("phyloseq_obj_16s.rds")

# -------- Light filtering --------
ps1 <- prune_samples(sample_sums(ps) > 200, ps)
tax  <- as.data.frame(phyloseq::tax_table(ps1))
ps1  <- prune_taxa(!is.na(tax$Phylum) & tax$Phylum != "", ps1)

# -------- GENUS MODE: agglomerate --------
ps_genus <- tax_glom(ps1, taxrank = "Genus", NArm = TRUE)
txg  <- as.data.frame(tax_table(ps_genus))
gvec <- as.character(txg$Genus); gvec[is.na(gvec) | gvec == ""] <- "Unclassified_Genus"
taxa_names(ps_genus) <- make.unique(gvec)

# -------- Output root --------
core_base_dir <- file.path(path, "result_and_plot", "core_output_genus")
fs::dir_create(core_base_dir)

# -------- Normalize Type labels --------
sd_all <- sample_data(ps_genus)
sd_all$Type <- as.character(sd_all$Type) |> trimws()
sd_all$Type[sd_all$Type %in% c("Root","Roots","root","roots")] <- "Root"
sd_all$Type[sd_all$Type %in% c("Rhizo","Rhizosphere","rhizo","rhizosphere","Rizo","Rizhosphere")] <- "Rhizosphere"
sd_all$Type <- factor(sd_all$Type, levels = c("Root","Rhizosphere"))
sample_data(ps_genus) <- sd_all

# ---------- Color palette helpers ----------
# Merge your palettes, remove duplicates, keep a high-contrast order
.base_merged_palette <- unique(c(
  # from mypal11 (distinct)
  "#2CA02C", "#E41A1C", "#FF7F0E", "#1F77B4", "#7F7F7F", "#9467BD","#450325",
  "#17BECF", "#8C564B", "#BCBD22", "#AEC7E8", "#1a391a", "#C7C7C7", "#F781BF",
  "#1F78B4",
  # from mypal1 (deduped)
  "#024CAA", "#F81FFF", "#347928", "#984EA3", "#1FE5FF", "#FFFF33",
  "#A65628", "#5C9599", "#66C2A5", "#8DA0CB", "#E78AC3", "#A6D854",
  "#6A3D9A", "#E5C494", "#FC8D62", "#ecdeb1" ,"#7C1FFF" , "#C05D7E"   # (dup kept out by unique)
))
# Get a palette of length n (extend if needed)
get_rank_palette <- function(n) {
  base <- .base_merged_palette
  if (n <= length(base)) return(base[seq_len(n)])
  # extend with evenly spaced distinct hues
  extra <- hcl.colors(n - length(base), "Dark3")
  c(base, extra)
}

# ---------- data helpers ----------
# mean composition (0–1) restricted to a set of taxa; returns a **named** vector
.mean_comp_for <- function(ps_subset, keep_taxa) {
  if (length(keep_taxa) == 0) return(setNames(numeric(0), character(0)))
  mat <- as(otu_table(ps_subset), "matrix")
  if (!taxa_are_rows(ps_subset)) mat <- t(mat)
  mat <- mat[rownames(mat) %in% keep_taxa, , drop = FALSE]
  if (nrow(mat) == 0) return(setNames(numeric(0), character(0)))
  cs <- colSums(mat); cs[cs == 0] <- 1
  rel <- sweep(mat, 2, cs, "/")
  out <- rowMeans(rel, na.rm = TRUE)
  out[order(out, decreasing = TRUE)]
}

# read a per-group core CSV (Genus, MeanRelAbundance) safely
.read_core_csv <- function(f) {
  read.csv(f, check.names = FALSE) |>
    mutate(Genus = as.character(Genus),
           MeanRelAbundance = as.numeric(MeanRelAbundance)) |>
    distinct(Genus, .keep_all = TRUE) |>
    arrange(desc(MeanRelAbundance))
}

# =========================
# CORE COMPUTE (or REUSE CSV) + PLOTS
# =========================
run_core <- function(ps_in, group_col, out_dir_prefix,
                     detection = 0.001, prevalence = 0.5,
                     top_n = NA,                 # NA = plot all core genera
                     reuse_csv_if_present = TRUE) {
  
  outdir <- file.path(core_base_dir, out_dir_prefix)
  fs::dir_create(outdir)
  stopifnot(group_col %in% colnames(sample_data(ps_in)))
  
  ps_comp <- microbiome::transform(ps_in, "compositional")
  md <- as(sample_data(ps_comp), "data.frame")
  groups <- factor(md[[group_col]])
  lvls <- levels(groups)
  
  core_lists  <- list()  # vector of Genus per group
  group_means <- list()  # named numeric vector per group (Genus -> mean rel.abund)
  
  for (lev in lvls) {
    fcsv <- file.path(outdir, paste0("core_genera_", group_col, "_", lev, ".csv"))
    if (reuse_csv_if_present && file.exists(fcsv)) {
      df <- .read_core_csv(fcsv)
      core_lists[[lev]]  <- df$Genus
      group_means[[lev]] <- setNames(df$MeanRelAbundance, df$Genus)
    } else {
      keep_ids <- rownames(md)[groups == lev]
      if (length(keep_ids) == 0) next
      ps_g <- prune_samples(keep_ids, ps_comp)
      cm <- microbiome::core_members(ps_g, detection = detection, prevalence = prevalence) |> unique()
      core_lists[[lev]] <- cm
      v <- .mean_comp_for(ps_g, cm)
      group_means[[lev]] <- v
      df_out <- tibble(Genus = names(v), MeanRelAbundance = as.numeric(v))
      still_missing <- setdiff(cm, df_out$Genus)
      if (length(still_missing) > 0) {
        df_out <- bind_rows(df_out, tibble(Genus = still_missing, MeanRelAbundance = 0))
      }
      write.csv(arrange(df_out, desc(MeanRelAbundance)), fcsv, row.names = FALSE)
    }
  }
  
  # ---- Union / intersection / presence ----
  all_union <- sort(unique(unlist(core_lists)))
  all_intersection <- if (length(core_lists)) Reduce(intersect, core_lists) else character(0)
  write.csv(data.frame(Genus = all_union),
            file.path(outdir, paste0("core_genera_union_", group_col, ".csv")), row.names = FALSE)
  write.csv(data.frame(Genus = all_intersection),
            file.path(outdir, paste0("core_genera_intersection_", group_col, ".csv")), row.names = FALSE)
  
  if (length(all_union) > 0) {
    presence <- do.call(cbind, lapply(lvls, function(lev) as.integer(all_union %in% core_lists[[lev]])))
    colnames(presence) <- lvls
    write.csv(data.frame(Genus = all_union, presence, check.names = FALSE),
              file.path(outdir, paste0("core_genus_presence_matrix_", group_col, ".csv")), row.names = FALSE)
  }
  
  # Wide table of group means (0 when absent)
  if (length(group_means) > 0) {
    all_gen <- sort(unique(unlist(lapply(group_means, names))))
    wide <- data.frame(Genus = all_gen, check.names = FALSE)
    for (lev in lvls) {
      v <- group_means[[lev]]
      wide[[lev]] <- if (length(v)) v[match(all_gen, names(v))] else 0
    }
    wide[is.na(wide)] <- 0
    write.csv(wide, file.path(outdir, paste0("core_genus_groupmeans_", group_col, ".csv")), row.names = FALSE)
  }
  
  message("Core (Genus) saved/reused in: ", outdir,
          " (detection=", detection, ", prevalence=", prevalence, ")")
  
  # ---------- Venn/Euler (two groups) ----------
  if (length(core_lists) == 2) {
    sets <- setNames(lapply(core_lists, unique), names(core_lists))
    fit <- eulerr::euler(sets)
    p_venn <- plot(fit, quantities = TRUE,
                   fills = list(fill = c("#f4c37a","#9ecae1"), alpha = 0.8),
                   edges = list(col = "black"),
                   labels = list(font = 2, cex = 1.2),
                   main = paste0("Core Overlap: ", paste(names(core_lists), collapse = " vs ")))
    ggsave(file.path(outdir, paste0("core_venn_", group_col, ".jpg")), p_venn, width = 10, height = 6, dpi = 300)
    ggsave(file.path(outdir, paste0("core_venn_", group_col, ".pdf")), p_venn, width = 10, height = 6)
  }
  
  # ---------- Heatmap ----------
  if (length(all_union) > 0) {
    presence_df <- read.csv(file.path(outdir, paste0("core_genus_presence_matrix_", group_col, ".csv")),
                            check.names = FALSE)
    pres_long <- pivot_longer(presence_df, -Genus, names_to = group_col, values_to = "Presence")
    order_genus_hm <- presence_df |>
      mutate(total = rowSums(across(all_of(lvls)))) |>
      arrange(desc(total)) |> pull(Genus)
    p_heat <- ggplot(pres_long,
                     aes(x = .data[[group_col]], y = factor(Genus, levels = order_genus_hm), fill = Presence)) +
      geom_tile() +
      scale_fill_gradient(limits = c(0,1), breaks = c(0,1), labels = c("0","1")) +
      labs(y = NULL, x = NULL, fill = "Core\npresence") +
      theme_minimal(base_size = 12) +
      theme(panel.grid = element_blank(),
            axis.text.y = element_text(size = 8))
    ggsave(file.path(outdir, paste0("core_heatmap_", group_col, ".jpg")), p_heat,
           width = 7.5, height = max(4, 0.15*nrow(presence_df)), dpi = 300)
    ggsave(file.path(outdir, paste0("core_heatmap_", group_col, ".pdf")), p_heat,
           width = 7.5, height = max(4, 0.15*nrow(presence_df)))
  }
  
  # ---------- (A) Per-group bar (ONLY that group's cores) — ordered + palette ----------
  if (length(group_means) > 0) {
    union_genera <- sort(unique(unlist(lapply(group_means, names))))
    if (!is.na(top_n)) {
      stacked <- do.call(c, group_means)
      maxmean <- tapply(stacked, names(stacked), max, na.rm = TRUE)
      union_genera <- names(sort(maxmean, decreasing = TRUE))[seq_len(min(top_n, length(maxmean)))]
    }
    comp_group <- bind_rows(lapply(names(group_means), function(lev){
      v <- group_means[[lev]]
      tibble(!!group_col := lev,
             Genus = union_genera,
             MeanRelAbund = if (length(v)) v[match(union_genera, names(v))] else 0) |>
        mutate(MeanRelAbund = tidyr::replace_na(MeanRelAbund, 0))
    }))
    # dominance rank
    order_genus <- comp_group |>
      group_by(Genus) |>
      summarise(total = sum(MeanRelAbund), .groups = "drop") |>
      arrange(desc(total)) |>
      pull(Genus)
    comp_group$Genus <- factor(comp_group$Genus, levels = order_genus)
    
    # palette: 1 = most abundant, 2 = second, etc.
    pal <- get_rank_palette(length(order_genus))
    names(pal) <- order_genus
    
    p_group <- ggplot(comp_group,
                      aes(x = .data[[group_col]], y = MeanRelAbund, fill = Genus)) +
      geom_bar(stat = "identity",
               position = position_stack(reverse = TRUE),  # top = most abundant
               width = 0.9, color = "white", linewidth = 0.2) +
      scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
      scale_fill_manual(values = pal, breaks = order_genus) +  # legend most -> least
      labs(x = group_col, y = "Mean relative abundance (0–1)", fill = "Genus",
           title = paste0("Core union composition by ", group_col, " (Genus cores only)")) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.major.x = element_blank(),
            axis.text.x = element_text(face = "bold"))
    
    ggsave(file.path(outdir, paste0("core_composition_", group_col, "_GENUS_groupmean.jpg")),
           p_group, width = 9, height = 5.5, dpi = 300)
    ggsave(file.path(outdir, paste0("core_composition_", group_col, "_GENUS_groupmean.pdf")),
           p_group, width = 9, height = 5.5)
  }
  
  # ---------- (B) Plant×Type one-bar facets — ordered + palette ----------
  md_all <- as(sample_data(ps_comp), "data.frame")
  if (all(c("Plant","Type") %in% names(md_all))) {
    combos <- unique(md_all[, c("Plant","Type"), drop = FALSE]) |> na.omit()
    
    comp_PT_list <- list()
    for (i in seq_len(nrow(combos))) {
      plev <- combos$Plant[i]; tlev <- combos$Type[i]
      keep_ids <- rownames(md_all)[md_all$Plant == plev & md_all$Type == tlev]
      if (length(keep_ids) == 0) next
      ps_sub <- prune_samples(keep_ids, ps_comp)
      core_ft <- microbiome::core_members(ps_sub, detection = detection, prevalence = prevalence)
      v <- .mean_comp_for(ps_sub, core_ft)
      comp_PT_list[[paste(plev, tlev, sep = "_")]] <- list(Plant = plev, Type = tlev, vec = v)
    }
    
    vecs <- lapply(comp_PT_list, `[[`, "vec")
    union_genera2 <- sort(unique(unlist(lapply(vecs, names))))
    if (length(union_genera2) > 0) {
      if (!is.na(top_n)) {
        stacked <- do.call(c, vecs)
        maxmean <- tapply(stacked, names(stacked), max, na.rm = TRUE)
        union_genera2 <- names(sort(maxmean, decreasing = TRUE))[seq_len(min(top_n, length(maxmean)))]
      }
      comp_PT <- bind_rows(lapply(comp_PT_list, function(el){
        v <- el$vec
        tibble(Plant = el$Plant, Type = el$Type,
               Genus = union_genera2,
               MeanRelAbund = if (length(v)) v[match(union_genera2, names(v))] else 0) |>
          mutate(MeanRelAbund = tidyr::replace_na(MeanRelAbund, 0))
      })) |>
        mutate(One = "All samples")
      
      # dominance rank across all panels
      order_genus2 <- comp_PT |>
        group_by(Genus) |>
        summarise(total = sum(MeanRelAbund), .groups = "drop") |>
        arrange(desc(total)) |>
        pull(Genus)
      comp_PT$Genus <- factor(comp_PT$Genus, levels = order_genus2)
      pal2 <- get_rank_palette(length(order_genus2)); names(pal2) <- order_genus2
      
      p_PT <- ggplot(comp_PT,
                     aes(x = One, y = MeanRelAbund, fill = Genus)) +
        geom_bar(stat = "identity",
                 position = position_stack(reverse = TRUE),  # top = most abundant
                 width = 0.55, color = "white", linewidth = 0.25) +
        facet_grid(rows = vars(Type), cols = vars(Plant), drop = FALSE) +
        scale_y_continuous(limits = c(0,1), expand = c(0,0), breaks = seq(0,1,0.25)) +
        scale_x_discrete(labels = NULL, breaks = NULL) +
        scale_fill_manual(values = pal2, breaks = order_genus2) +
        labs(x = NULL, y = "Relative abundance (0–1)", fill = "Genus") +
        theme_minimal(base_size = 12) +
        theme(panel.grid.major.x = element_blank(),
              strip.text = element_text(face = "bold"))
      
      ggsave(file.path(outdir, paste0("core_composition_", group_col, "_GENUS_faceted_groups.jpg")),
             p_PT, width = 10, height = 6.5, dpi = 300)
      ggsave(file.path(outdir, paste0("core_composition_", group_col, "_GENUS_faceted_groups.pdf")),
             p_PT, width = 10, height = 6.5)
    }
  }
  
  invisible(NULL)
}

# =========================
# RUNS
# =========================
ps_work <- ps_genus

# Between plants (Corn vs Wheat)
run_core(ps_work, group_col = "Plant", out_dir_prefix = "BetweenPlants_Plant",
         detection = 0.001, prevalence = 0.5, top_n = NA, reuse_csv_if_present = TRUE)

# Within Corn (Root vs Rhizosphere)
md_all   <- as(sample_data(ps_work), "data.frame")
corn_ids <- rownames(md_all)[md_all$Plant == "Corn"]
ps_corn  <- prune_samples(corn_ids, ps_work)
if (length(unique(as.character(sample_data(ps_corn)$Type))) >= 2) {
  run_core(ps_corn, group_col = "Type", out_dir_prefix = "WithinCorn_Type",
           detection = 0.001, prevalence = 0.5, top_n = NA, reuse_csv_if_present = TRUE)
} else message("Skipping Within Corn (Type) — fewer than 2 levels in Type.")

# Within Wheat (Root vs Rhizosphere)
wheat_ids <- rownames(md_all)[md_all$Plant == "Wheat"]
ps_wheat  <- prune_samples(wheat_ids, ps_work)
if (length(unique(as.character(sample_data(ps_wheat)$Type))) >= 2) {
  run_core(ps_wheat, group_col = "Type", out_dir_prefix = "WithinWheat_Type",
           detection = 0.001, prevalence = 0.5, top_n = NA, reuse_csv_if_present = TRUE)
} else message("Skipping Within Wheat (Type) — fewer than 2 levels in Type.")

message("\nDONE. Plotted ALL core genera with high-contrast ranked colors (no 'Others').\n")
