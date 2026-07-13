library(dplyr)
library(ggplot2)
library(ANCOMBC)
library(tibble)
library(ggpubr)
library(phyloseq)
library(purrr)
library(patchwork)
library(ggtext)

# Set path and load phyloseq object
path <- "/home/bio/Genomics/dada2_github/malika/malika_16s/16s_vaginal_microbiota_malika"
setwd(path)
ps <- base::readRDS("results/physeq_obj_800_rarefy.rds")
ps <- subset_taxa(ps, Phylum != "" & !is.na(Phylum))
colnames(sample_data(ps))
sample_data(ps)$Group <-sample_data(ps)$Sexually.Transmitted.Infections
sample_data(ps)$Group <- trimws(sample_data(ps)$Group)  # remove leading/trailing spaces
sample_data(ps)$Group[sample_data(ps)$Group == "yes"] <- "Yes"
sample_data(ps)$Group
table(sample_data(ps)$Group)
factor <- "Sexually.Transmitted.Infections"
# Define group cutoffs dynamically
cut1 <- "Yes"
cut2 <- "No"
# Create new metadata
meta <- sample_data(ps) %>%
  data.frame() %>%
  dplyr::select(Category, Group) %>%
  mutate(Group = na_if(as.character(Group), "MD"),
         Group = na_if(Group, "NP"),
          ) %>% #Group = as.numeric(Group)
  filter(!is.na(Category), !is.na(Group)) %>%
  mutate(Pregnancy.Group = case_when(
    Group == cut1 ~ "Group1",
    Group == cut2 ~ "Group2",
    TRUE ~ NA_character_
  ))

# Assign dynamic labels
group_labels <- c(
  paste0("=", cut1),
  paste0("=", cut2)
)

meta$Pregnancy.Group <- factor(meta$Pregnancy.Group,
                               labels = group_labels)
unique_categories <- unique(meta$Category)
ref_levels <- levels(meta$Pregnancy.Group)

# Extract taxonomy
tax_df <- as.data.frame(phyloseq::tax_table(ps)) %>% rownames_to_column("Taxon")
rank_prefixes <- c(Kingdom = "k_", Phylum = "p_", Class = "c_", Order = "o_", Family = "f_", Genus = "g_")
tax_df <- tax_df %>%
  mutate(BestResolution = pmap_chr(select(., all_of(names(rank_prefixes))), function(...) {
    vals <- list(...)
    for (i in length(vals):1) {
      if (!is.na(vals[[i]]) && vals[[i]] != "") {
        return(paste0(rank_prefixes[i], vals[[i]]))
      }
    }
    return(NA_character_)
  }))

all_plots <- list()
all_signif_tables <- list()
plot_letters <- c("A", "B", "C")
i <- 1

for (ref in ref_levels) {
  message("Running ANCOM-BC with reference: ", ref)
  
  meta$Pregnancy.Group <- factor(meta$Pregnancy.Group, levels = c(ref, setdiff(ref_levels, ref)))
  sample_data(ps) <- meta
  
  lfc_list <- list()
  sig_list <- list()
  
  for (cat in unique_categories) {
    sample_ids <- rownames(meta[meta$Category == cat, ])
    ps_sub <- prune_samples(sample_names(ps) %in% sample_ids, ps)
    ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
    
    out <- ancombc(phyloseq = ps_sub, formula = "Pregnancy.Group", p_adj_method = "fdr", group = "Pregnancy.Group", alpha = 0.05)
    
    lfc_df <- out$res$lfc %>%
      as.data.frame() %>%
      tibble::rownames_to_column("Taxon") %>%
      mutate(Category = cat)
    
    sig_df <- out$res$diff_abn %>%
      as.data.frame() %>%
      tibble::rownames_to_column("Taxon") %>%
      mutate(Category = cat)
    
    lfc_list[[cat]] <- lfc_df
    sig_list[[cat]] <- sig_df
  }
  
  lfc_all <- bind_rows(lfc_list)
  sig_all <- bind_rows(sig_list)
  
  group_lfc_cols <- grep("^Pregnancy\\.Group", colnames(lfc_all), value = TRUE)
  group_sig_cols <- grep("^Pregnancy\\.Group", colnames(sig_all), value = TRUE)
  
  lfc_long <- lfc_all %>%
    dplyr::select(Taxon, Category, all_of(group_lfc_cols)) %>%
    tidyr::pivot_longer(cols = all_of(group_lfc_cols), names_to = "Pregnancy.Group", values_to = "logFC") %>%
    mutate(Pregnancy.Group = gsub("Pregnancy.Group", "", Pregnancy.Group))
  
  sig_taxa <- sig_all %>%
    dplyr::select(Taxon, Category, all_of(group_sig_cols)) %>%
    tidyr::pivot_longer(cols = all_of(group_sig_cols), names_to = "Pregnancy.Group", values_to = "Significant") %>%
    mutate(Pregnancy.Group = gsub("Pregnancy.Group", "", Pregnancy.Group))
  
  # Save significant taxa table
  signif_table <- sig_taxa %>% filter(Significant == TRUE)
  all_signif_tables[[ref]] <- signif_table
  write.csv(signif_table, paste0("significant_taxa_",factor,"_", ref, ".csv"), row.names = FALSE)
  
  # ASV mapping
  taxa_names_lookup <- tibble::tibble(Taxon = as.character(1:ntaxa(ps)), ASV_ID = taxa_names(ps))
  sig_taxa_named <- sig_taxa %>% left_join(taxa_names_lookup, by = "Taxon") %>% dplyr::select(-Taxon) %>% dplyr::rename(Taxon = ASV_ID)
  lfc_long_named <- lfc_long %>% left_join(taxa_names_lookup, by = "Taxon") %>% dplyr::select(-Taxon) %>% dplyr::rename(Taxon = ASV_ID)
  
  # Merge for plotting
  plot_data <- lfc_long_named %>%
    left_join(sig_taxa_named, by = c("Taxon", "Category", "Pregnancy.Group")) %>%
    mutate(Significant = ifelse(is.na(Significant), FALSE, Significant)) %>%
    left_join(tax_df, by = "Taxon") %>%
    mutate(Label = BestResolution,
           LabelStar = ifelse(Significant,
                              paste0("<b style='color:black;'>", Label, "</b><span style='color:red; font-size:18px;'>*</span>"),
                              paste0("<b style='color:black;'>", Label, "</b>")))
  
  p <- ggplot(plot_data, aes(x = logFC, y = reorder(LabelStar, logFC), fill = Pregnancy.Group)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.7, color = "black") +
    facet_wrap(~ Category, scales = "free_y") +
    theme_minimal(base_size = 14) +
    labs(
      x = paste("Log Fold Change (vs", ref, ")"),
      y = "Taxa",
      title = paste0(plot_letters[i],")" )
    ) +
    scale_fill_brewer(palette = "Set1", name = NULL) +
    theme(
      axis.text.y = element_markdown(size = 9),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom"
    )
  
  all_plots[[ref]] <- p
  i <- i + 1
}

# Save individual plots
walk2(all_plots, names(all_plots), ~ ggsave(paste0("ancombc_",factor,"_" ,.y, "_ref_with_stars.jpeg"), .x, width = 10, height = 7))

# Combine annotated plots
combined_plot <- wrap_plots(all_plots, ncol = 1)
ggsave(paste0("ancombc_",factor,"_" ,"combine.jpeg"), combined_plot, width = 10, height = 15,dpi=300)

