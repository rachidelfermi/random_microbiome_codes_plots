############################################################
# SANKEY — ITS DATA (ORIGINAL + STATS ONLY 🔥)
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(networkD3)
  library(htmlwidgets)
  library(fs)
  library(webshot2)
})

############################################################
# PATH
############################################################
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"
setwd(path)

ps0 <- readRDS("phyloseq_ITS.rds")

snapath <- file.path(path, "result_sankey_species")
dir_create(snapath)

############################################################
# CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps0))

meta$species     <- trimws(meta$species)
meta$sample_type <- trimws(meta$sample_type)

meta$Group <- meta$sample_type

sample_data(ps0) <- meta

############################################################
# SPECIES LIST + GLOBAL
############################################################
species_list <- unique(meta$species)
species_list <- c("GLOBAL", species_list)

############################################################
# LOOP
############################################################
for (sp in species_list) {
  
  cat("\n==============================\n")
  cat("Processing:", sp, "\n")
  
  ##########################################################
  # SUBSET
  ##########################################################
  if (sp == "GLOBAL") {
    ps <- ps0
  } else {
    ps <- subset_samples(ps0, species == sp)
  }
  
  ##########################################################
  # FILTER
  ##########################################################
  ps <- prune_samples(sample_sums(ps) > 1000, ps)
  
  meta_tmp <- data.frame(sample_data(ps))
  valid_groups <- names(table(meta_tmp$Group)[table(meta_tmp$Group) >= 3])
  ps <- subset_samples(ps, Group %in% valid_groups)
  
  if (nsamples(ps) < 3) {
    cat("❌ Skipped\n")
    next
  }
  
  ##########################################################
  # BUILD DATA
  ##########################################################
  df <- psmelt(ps)
  
  df <- df %>%
    group_by(OTU, Group) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    pivot_wider(
      names_from  = Group,
      values_from = Abundance,
      values_fill = 0
    )
  
  ##########################################################
  # ENSURE COMPARTMENTS
  ##########################################################
  for (col in c("Rhizosphere","Root","Shoot")) {
    if (!col %in% colnames(df)) df[[col]] <- 0
  }
  
  ##########################################################
  # TAXONOMY
  ##########################################################
  tax <- as.data.frame(tax_table(ps))
  tax$OTU <- rownames(tax)
  
  df <- df %>%
    left_join(tax, by = "OTU") %>%
    mutate(
      Taxon = case_when(
        is.na(Genus) | Genus == "" | Genus == "Unassigned" ~ "unassigned",
        TRUE ~ paste0("<i>", Genus, "</i>")
      )
    )
  
  ##########################################################
  # TOTAL
  ##########################################################
  df$Total <- df$Rhizosphere + df$Root + df$Shoot
  
  ##########################################################
  # 🔥 ADD STATS (NO IMPACT ON SANKEY)
  ##########################################################
  asv_table_out <- df %>%
    mutate(
      asvid = OTU,
      role = case_when(
        Root > 0 & Shoot > 0 ~ "transmitted",
        Root == 0 & Shoot > 0 ~ "recruited",
        Root > 0 & Shoot == 0 ~ "root_only",
        TRUE ~ "other"
      )
    ) %>%
    dplyr::select(asvid, Taxon, Rhizosphere, Root, Shoot, role)
  
  stats_flow <- asv_table_out %>%
    group_by(role) %>%
    summarise(
      n_ASV = n(),
      total_shoot_abundance = sum(Shoot),
      .groups = "drop"
    ) %>%
    mutate(
      perc_ASV = round(100 * n_ASV / sum(n_ASV), 2),
      perc_abundance = round(100 * total_shoot_abundance / sum(total_shoot_abundance), 2)
    )
  
  ##########################################################
  # SAVE STATS
  ##########################################################
  sp_clean <- gsub(" ", "_", sp)
  
  write.csv(
    asv_table_out,
    file.path(snapath, paste0("ASV_table_", sp_clean, ".csv")),
    row.names = FALSE
  )
  
  write.csv(
    stats_flow,
    file.path(snapath, paste0("Flow_stats_", sp_clean, ".csv")),
    row.names = FALSE
  )
  
  cat("\n📊 FLOW STATS:\n")
  print(stats_flow)
  
  ##########################################################
  # SANKEY (UNCHANGED 🔥)
  ##########################################################
  df_plot <- df %>% filter(Taxon != "unassigned")
  
  TOP_N <- 100
  
  top_taxa <- df_plot %>%
    arrange(desc(Total)) %>%
    slice(1:TOP_N) %>%
    pull(Taxon)
  
  df_plot <- df_plot %>% filter(Taxon %in% top_taxa)
  
  df_plot <- df_plot %>%
    mutate(
      Root_state = ifelse(Root > 0, "Root", "Lost_Root"),
      origin = case_when(
        Root > 0 & Shoot > 0 ~ "Root_transmitted",
        Root == 0 & Shoot > 0 ~ "Recruited",
        TRUE ~ NA_character_
      )
    )
  
  links1 <- df_plot %>%
    group_by(Root_state) %>%
    summarise(value = n(), .groups = "drop") %>%
    mutate(source = "Rhizosphere", target = Root_state, group = "soil_flow")
  
  links2 <- df_plot %>%
    filter(Root > 0 & Shoot > 0) %>%
    summarise(value = n(), .groups = "drop") %>%
    mutate(source = "Root", target = "Shoot", group = "root_to_shoot")
  
  links3 <- df_plot %>%
    filter(Root == 0 & Shoot > 0) %>%
    summarise(value = n(), .groups = "drop") %>%
    mutate(source = "Lost_Root", target = "Shoot", group = "recruitment")
  
  links4 <- df_plot %>%
    filter(Shoot > 0) %>%
    group_by(Taxon, origin) %>%
    summarise(value = n(), .groups = "drop") %>%
    mutate(source = "Shoot", target = Taxon, group = origin)
  
  links <- bind_rows(links1, links2, links3, links4)
  
  nodes <- data.frame(name = unique(c(links$source, links$target)))
  nodes$ID <- 0:(nrow(nodes)-1)
  
  links <- links %>%
    left_join(nodes, by = c("source" = "name")) %>%
    rename(source_id = ID) %>%
    left_join(nodes, by = c("target" = "name")) %>%
    rename(target_id = ID)
  
  ColourScal <- '
  d3.scaleOrdinal()
    .domain(["soil_flow","root_to_shoot","recruitment",
             "Root_transmitted","Recruited"])
    .range(["#AF1C00","#0072B2","#984EA3",
            "#0072B2","#984EA3"])
  '
  
  p <- sankeyNetwork(
    Links = links,
    Nodes = nodes,
    Source = "source_id",
    Target = "target_id",
    Value  = "value",
    NodeID = "name",
    LinkGroup = "group",
    sinksRight = FALSE,
    colourScale = ColourScal,
    fontSize = 14,
    nodeWidth = 25
  )
  
  p <- htmlwidgets::onRender(p, '
  function(el) {
    var colors = {
      "Rhizosphere": "#AF1C00",
      "Root": "#0072B2",
      "Shoot": "#009E73",
      "Lost_Root": "#984EA3"
    };

    d3.select(el).selectAll(".node rect")
      .style("fill", function(d) {
        return colors[d.name] || "#CCCCCC";
      });
  }')
  
  print(p)
  
  ##########################################################
  # SAVE
  ##########################################################
  html_file <- file.path(
    snapath,
    paste0("Sankey_", sp_clean, ".html")
  )
  
  saveNetwork(p, html_file)
  
  webshot2::webshot(
    html_file,
    file.path(snapath, paste0("Sankey_", sp_clean, ".png")),
    vwidth = 1200,
    vheight = 600
  )
  
  cat("✅ Done:", sp, "\n")
}

############################################################
message("🔥 DONE — SANKEY + STATS (UNCHANGED PLOT)")