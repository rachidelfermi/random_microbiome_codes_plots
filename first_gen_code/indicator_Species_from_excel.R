#!/usr/bin/env Rscript

# ============================================================
# Recreate Indicator Species (IndVal) plot
# FROM EXISTING EXCEL FILE (Sheet 1)
# ============================================================

library(readxl)
library(dplyr)
library(ggplot2)
library(stringr)
library(fs)

# ---------------------------
# 1. PATHS
# ---------------------------

path <- "/home/bio/Genomics/dada2_github/bulbul/results/new_its/result_and_plot/Figure7_Indicator_Soybean_Root_vs_Rhizo"
dir_create(path)
setwd(path)

infile <- "all_indicator_asvs.xlsx"

out_pdf <- "Figure7_IndVal_Root_vs_Rhizosphere.pdf"
out_png <- "Figure7_IndVal_Root_vs_Rhizosphere.png"

# ---------------------------
# 2. READ DATA (SHEET 1)
# ---------------------------

df <- read_excel(infile, sheet = 1)

# ---------------------------
# 3. CLEAN & STANDARDIZE
# ---------------------------
colnames(df)

df <- df %>%
  rename(
    IndVal = stat,
    pval   = p.value
  ) %>%
  mutate(
    Group = case_when(
      index == 1 ~ "Rhizosphere",
      index == 2 ~ "Root",
      TRUE ~ NA_character_
    ),
    Genus = ifelse(is.na(Genus) | Genus == "", "Unclassified", Genus),
    logP  = -log10(pval)
  ) %>%
  filter(!is.na(Group))

# ---------------------------
# 4. OPTIONAL: keep top indicators per group
# (REMOVE this block if you want ALL taxa)
# ---------------------------

df <- df %>%
  arrange(Group, desc(IndVal)) %>%
  group_by(Group) %>%
  slice_head(n = 25) %>%
  ungroup()

# ---------------------------
# 5. ORDER GENUS FOR PLOTTING
# ---------------------------

df$Genus <- factor(
  df$Genus,
  levels = rev(unique(df$Genus))
)

# ---------------------------
# 6. PLOT (IndVal score)
# ---------------------------
table(df$Sample_type, useNA = "ifany")

p <- ggplot(df, aes(
  x = IndVal,
  y = Genus,
  color = Group
)) +
  geom_point(aes(size = logP), alpha = 0.85) +
  scale_size_continuous(
    range = c(2.5, 7),
    name = expression(-log[10](p))
  ) +
  scale_color_manual(
    values = c(
      "Root" = "#1f78b4",
      "Rhizosphere" = "#e31a1c"
    )
  ) +
  labs(
    x = "IndVal Score (Specificity × Fidelity)",
    y = "Genus"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.y  = element_text(size = 10, face = "bold"),
    axis.title   = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    plot.margin  = margin(10, 20, 10, 10)
  )

print(p)

# ---------------------------
# 7. SAVE
# ---------------------------

cat("\n✅ Figure recreated successfully (Sheet 1)\n")
cat("Saved as:\n- ", out_pdf, "\n- ", out_png, "\n")
