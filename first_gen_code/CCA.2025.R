



library(vegan)
library(ggplot2)
library(ggrepel)
library(openxlsx)


genus <- read.csv("genus_abundance_table.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("filteredfinal_metadata.csv", row.names = 1, check.names = FALSE)


rownames(genus) <- as.character(rownames(genus))
rownames(meta) <- as.character(rownames(meta))
meta$`Sample type` <- trimws(meta$`Sample type`)


env_vars <- c("Altitude (m)", "pH", "EC µS/cm", "CaCO3 %", "Calcaire\nactif %",
              "P2O5 (mg/ Kg)", "MO %", "N %", "K2O ( mg/kg)")
meta_env <- meta[complete.cases(meta[, env_vars]), env_vars]
genus <- genus[rownames(meta_env), ]
meta_env <- meta_env[rownames(genus), ]


genus_hell <- decostand(genus, method = "hellinger")

############# -- CCA ---##########################
cca_model <- cca(genus_hell ~ ., data = meta_env)


fit <- envfit(cca_model, meta_env, permutations = 999)
env_scores <- scores(fit, display = "vectors")
pvals <- fit$vectors$pvals


genus_scores <- scores(cca_model, display = "species", scaling = 2)
top_20 <- names(sort(colMeans(genus), decreasing = TRUE)[1:20])
genus_df <- as.data.frame(genus_scores[top_20, ])
genus_df$Genus <- rownames(genus_df)

env_df <- as.data.frame(env_scores)
env_df$p_value <- pvals
env_df$Variable <- rownames(env_df)
env_df$Significant <- env_df$p_value < 0.05
env_df$color <- ifelse(env_df$Significant, "blue", "gray50")


ggplot() +
  geom_text_repel(data = genus_df, aes(x = CCA1, y = CCA2, label = Genus),
                  size = 3.2, color = "darkred", segment.color = NA) +
  geom_segment(data = env_df,
               aes(x = 0, y = 0, xend = CCA1, yend = CCA2),
               arrow = arrow(length = unit(0.2, "cm")),
               color = env_df$color) +
  geom_text_repel(data = env_df, aes(x = CCA1, y = CCA2, label = Variable),
                  color = env_df$color, size = 3.2, segment.color = NA) +
  theme_minimal() +
  labs(title = "CCA Biplot: Top 20 Genera", x = "CCA1", y = "CCA2")


wb <- createWorkbook()
addWorksheet(wb, "GenusScores")
addWorksheet(wb, "Envfit")
writeData(wb, "GenusScores", genus_df)
writeData(wb, "Envfit", env_df)
saveWorkbook(wb, "CCA_Results_Final.xlsx", overwrite = TRUE)

