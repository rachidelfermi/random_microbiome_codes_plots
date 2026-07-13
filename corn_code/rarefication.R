# ===========================
# Rarefaction: Plant × Type
# ===========================
library(ggplot2)
library(edgeR)
library(DESeq2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)
library(ggClusterNet)
library(dplyr)
library(fs)
library(vegan)

#---------------------- Paths & data ----------------------#
path <- "/home/bio/Genomics/dada2_github/bulbul/wheat_and_corn/corn_wheat/ITS"  # CHANGE ME if needed
setwd(path)
ps <- base::readRDS("phyloseq_obj_its.rds")

alppath <- file.path(path, "result_and_plot")
dir_create(alppath)

method  <- "Richness"       # rarefaction index label on y-axis
group   <- "Type"           # primary grouping for color
facetby <- "Plant"          # facet panel

rarepath <- file.path(alppath, paste0("rarefaction/","rarefaction_", method))
dir_create(rarepath)

#---------------------- Prep ----------------------#
ps <- prune_samples(sample_sums(ps) >= 0, ps)

# OPTIONAL: if your object has 'Groups' you no longer need this
# sample_data(ps)$Group <- sample_data(ps)$Groups

# sanity check for required columns
md <- as.data.frame(sample_data(ps))
needed_cols <- c("Plant", "Type")
missing_cols <- setdiff(needed_cols, colnames(md))
if (length(missing_cols) > 0) {
  stop(paste("Missing required metadata column(s):", paste(missing_cols, collapse = ", ")))
}

#---------------------- Rarefaction helper ----------------------#
phyRare <- function(ps, N = 3000) {
  otb  <- as.data.frame(t(ggClusterNet::vegan_otu(ps)))
  otb1 <- vegan::rrarefy(t(otb), N)
  phyloseq::phyloseq(
    phyloseq::otu_table(as.matrix(otb1), taxa_are_rows = FALSE),
    phyloseq::sample_data(ps)
  )
}

#---------------------- Sweep depths ----------------------#
start <- 100
step  <- 3000
depths <- seq(start, max(sample_sums(ps)), by = step)

result <- NULL
for (i in depths) {
  psRe <- phyRare(ps, N = i)
  
  if (method == "Richness") {
    count <- as.data.frame(t(ggClusterNet::vegan_otu(psRe)))
    x <- t(count)                     # rows=samples, cols=OTUs
    est <- vegan::estimateR(x)
    index <- est[1, ]                 # S.obs (observed richness)
  } else if (method %in% c("ACE")) {
    ap_phy <- phyloseq::estimate_richness(psRe, measures = method)
    index  <- ap_phy$ACE
  } else {
    alp_mic <- microbiome::alpha(psRe, index = method)
    index   <- alp_mic[, 1]
  }
  
  tab <- data.frame(
    ID = names(sample_sums(psRe)),
    i  = i,
    index = as.numeric(index),
    row.names = NULL,
    check.names = FALSE
  )
  result <- rbind(result, tab)
}

#---------------------- Mask depths beyond library size ----------------------#
lib_sizes <- sample_sums(ps)
result <- result %>%
  group_by(ID) %>%
  mutate(index = ifelse(i > lib_sizes[ID][[1]], NA_real_, index)) %>%
  ungroup()

#---------------------- Attach Plant & Type ----------------------#
md <- phyloseq::sample_data(ps) %>%
  as.matrix() %>%                      # <- key: strip sample_data first
  tibble::as_tibble(rownames = "ID") %>%
  dplyr::select(ID, Plant, Type)

result <- dplyr::left_join(result, md, by = "ID") %>% dplyr::filter(!is.na(index))

#---------------------- Theme ----------------------#
main_theme <- theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold")
  )

#---------------------- Plots ----------------------#
# 1) Per-sample curves, colored by Type, faceted by Plant
p_samples <- ggplot(result, aes(x = i, y = index, group = ID, color = .data[[group]])) +
  geom_line(alpha = 0.7) +
  facet_wrap(as.formula(paste("~", facetby)), scales = "free_y") +
  labs(x = "Sequencing depth (reads)", y = method, color = group,
       title = paste("Rarefaction (samples) —", group, "within", facetby)) +
  main_theme

# 2) Group means per depth (Type within Plant)
data_means <- result %>%
  group_by(.data[[facetby]], .data[[group]], i) %>%
  summarise(mean = mean(index, na.rm = TRUE),
            sd   = sd(index, na.rm = TRUE),
            .groups = "drop")

p_group_mean <- ggplot(data_means, aes(x = i, y = mean, color = .data[[group]])) +
  geom_line(size = 1) +
  facet_wrap(as.formula(paste("~", facetby)), scales = "free_y") +
  labs(x = "Sequencing depth (reads)", y = paste(method, "(mean)"), color = group,
       title = paste("Rarefaction (group means) —", group, "within", facetby)) +
  main_theme

# 3) Group means + SD ribbon per Plant × Type
p_group_sd <- ggplot(data_means, aes(x = i, y = mean, color = .data[[group]], fill = .data[[group]])) +
  geom_ribbon(aes(ymin = pmax(mean - sd, 0), ymax = mean + sd), alpha = 0.25, color = NA) +
  geom_line(size = 1) +
  facet_wrap(as.formula(paste("~", facetby)), scales = "free_y") +
  labs(x = "Sequencing depth (reads)", y = paste(method, "(mean ± SD)"), color = group, fill = group,
       title = paste("Rarefaction (mean ± SD) —", group, "within", facetby)) +
  main_theme

#---------------------- Export ----------------------#
# Data table
raretab <- result
write.csv(raretab, file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_data.csv")), row.names = FALSE)

# Plots
ggsave(file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_samples.pdf")),   p_samples,   width = 10, height = 6)
ggsave(file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_groupMean.pdf")), p_group_mean, width = 10, height = 6)
ggsave(file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_groupSD.pdf")),   p_group_sd,   width = 10, height = 6)

ggsave(file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_samples.jpg")),   p_samples,   width = 10, height = 6, dpi = 300)
ggsave(file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_groupMean.jpg")), p_group_mean, width = 10, height = 6, dpi = 300)
ggsave(file.path(rarepath, paste0(facetby, "_", group, "_Alpha_rare_groupSD.jpg")),   p_group_sd,   width = 10, height = 6, dpi = 300)

# Quick on-screen preview
print(p_samples)
print(p_group_mean)
print(p_group_sd)
