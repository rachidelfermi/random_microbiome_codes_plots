############################################################

# ALPHA DIVERSITY — SINGLE SPECIES (CLEAN + FIXED)

############################################################

rm(list = ls())

############################################################

# LIBRARIES

############################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(phyloseq)
  library(vegan)
  library(EasyStat)
  library(ggsignif)
})

############################################################

# THEME

############################################################
mytheme1 = theme_bw() + theme(
  panel.background=element_blank(),
  panel.grid=element_blank(),
  legend.position="right",
  legend.title=element_blank(),
  legend.background=element_blank(),
  legend.key=element_blank(),
  plot.title=element_text(hjust=0.5, face="bold"),
  axis.title.y=element_text(face="bold", size=13),
  axis.title.x=element_text(face="bold", size=13),
  axis.text=element_text(face="bold"),
  axis.text.x=element_text(angle=0, face="bold"),
  axis.text.y=element_text(face="bold")
)

############################################################

# COLORS

############################################################
comp_colors <- c(
  "Root"        = "#0072B2",
  "Shoot"       = "#009E73",
  "Rhizosphere" = "#AF1C00"
)

############################################################

# PATH + DATA

############################################################
############################################################
# PATH + DATA
############################################################
path <- "/home/bio/Genomics/dada2_github/bulbul/karim/Artemisi_ microbiome_analysis_ITS"
setwd(path)

ps <- readRDS("phyloseq_ITS.rds")

############################################################

# SELECT SPECIES (MANUAL)
unique(sample_data(ps)$species)
############################################################
SPECIES <- "A. mesatlantica "   # <<< CHANGE HERE

ps <- subset_samples(ps, species == SPECIES)

cat("\n📌 Selected species:", SPECIES, "\n")

############################################################

# OUTPUT PATHS

############################################################
result_path <- file.path("result_alpha_species", gsub(" ", "_", SPECIES))
dir_create(result_path)

############################################################

# GROUP (sample_type)

############################################################
sample_data(ps)$Group <- trimws(sample_data(ps)$sample_type)

############################################################

# FILTER LOW DEPTH

############################################################
ps <- prune_samples(sample_sums(ps) > 1000, ps)

############################################################

# FILTER GROUPS WITH ≥3 REPLICATES

############################################################
meta <- data.frame(sample_data(ps))

cat("\n📊 Replicates per group:\n")
print(table(meta$Group))

valid_groups <- names(table(meta$Group)[table(meta$Group) >= 3])

cat("\n✅ Keeping groups:\n")
print(valid_groups)

ps <- subset_samples(ps, Group %in% valid_groups)

if (nsamples(ps) < 3) {
  stop("❌ Not enough samples after filtering")
}

############################################################

# AXIS ORDER

############################################################
axis_order <- c("Rhizosphere","Root","Shoot")

############################################################

# ❌ NO RAREFACTION

############################################################
ps11 <- ps

############################################################

# ALPHA METRICS — BULLETPROOF

############################################################

otu <- as.data.frame(phyloseq::otu_table(ps11))
otu <- as.matrix(otu)

if (ncol(otu) == nsamples(ps11)) {
  otu <- t(otu)
}

cat("OTU dim:", dim(otu), "\n")
cat("Samples:", nsamples(ps11), "\n")

if (nrow(otu) != nsamples(ps11)) {
  stop("❌ OTU orientation still wrong")
}

otu <- otu[rowSums(otu) > 0, ]

Shannon     <- vegan::diversity(otu, index = "shannon")
Simpson     <- vegan::diversity(otu, index = "simpson")
Inv_Simpson <- vegan::diversity(otu, index = "invsimpson")

S <- vegan::specnumber(otu)

Pielou_evenness  <- Shannon / log(pmax(S, 1))
Simpson_evenness <- Inv_Simpson / pmax(S, 1)

est <- vegan::estimateR(otu)

Richness <- est["S.obs", ]
Chao1    <- est["S.chao1", ]
ACE      <- est["S.ACE", ]

report <- data.frame(
  Shannon = Shannon,
  Simpson = Simpson,
  Inv_Simpson = Inv_Simpson,
  Pielou_evenness = Pielou_evenness,
  Simpson_evenness = Simpson_evenness,
  Richness = Richness,
  Chao1 = Chao1,
  ACE = ACE
)

############################################################

# MERGE METADATA

############################################################
meta_df <- data.frame(sample_data(ps11))
alp <- cbind(meta_df[rownames(report), ], report)

############################################################

# STATS

############################################################
data <- data.frame(
  ID = 1:nrow(alp),
  group = alp$Group,
  Shannon = alp$Shannon,
  Simpson = alp$Simpson,
  Chao1 = alp$Chao1
)

result <- EasyStat::MuiaovMcomper2(data = data, num = c(3:5))

write.csv(result,
          file.path(result_path, paste0("alpha_letters_", gsub(" ", "_", SPECIES), ".csv")),
          row.names = FALSE
)

############################################################

# P-VALUES

############################################################
metrics <- c("Shannon","Inv_Simpson","Pielou_evenness",
             "Simpson_evenness","Richness","Chao1","ACE")

pval_table <- map_df(metrics, function(metric){
  mod <- aov(as.formula(paste(metric, "~ Group")), data = alp)
  tibble(
    Metric = metric,
    Overall_p = summary(mod)[[1]]["Group","Pr(>F)"]
  )
})

write.csv(pval_table,
          file.path(result_path, paste0("alpha_pvalues_", gsub(" ", "_", SPECIES), ".csv")),
          row.names = FALSE
)

############################################################

# BOXPLOT

############################################################
result1 <- EasyStat::FacetMuiPlotresultBox(
  data = data,
  num = c(3:5),
  result = result,
  sig_show ="abc",
  ncol = 3
)

p <- result1[[1]] +
  scale_x_discrete(limits = axis_order) +
  scale_fill_manual(values = comp_colors) +
  mytheme1 +
  labs(
    title = paste("Alpha diversity —", SPECIES),
    x = "Sample type",
    y = "Diversity index"
  )
p
ggsave(
  file.path(result_path, paste0("alpha_boxplot_", gsub(" ", "_", SPECIES), ".jpeg")),
  p, width = 10, height = 6, dpi = 300
)

############################################################

# SAVE TABLE

############################################################
write.csv(alp,
          file.path(result_path, paste0("alpha_table_", gsub(" ", "_", SPECIES), ".csv")),
          row.names = TRUE
)

cat("\n✅ DONE — ALPHA PIPELINE FOR:", SPECIES, "\n")

