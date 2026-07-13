library(tidyverse)

# Step 1: Read the full file
raw_lines <- read_lines("2025.05.21 Plant_type indicator species.txt")
trimmed_lines <- str_trim(raw_lines)

# Step 2: Identify lines that start new groups
group_lines <- which(str_detect(trimmed_lines, "^Group "))

# Step 3: Extract ASVs and assign known group names
# Define only the three known clean group names
target_groups <- c("Shrub", "Small vegetation", "Tree")

asv_list <- list()

for (i in seq_along(group_lines)) {
  header_line <- trimmed_lines[group_lines[i]]
  
  # Check if it matches a known group (and not a combo or malformed)
  group_name <- str_match(header_line, "^Group\\s+(.*?)\\s+#sps")[,2]
  
  # Skip malformed or combo groups
  if (is.na(group_name) || !(group_name %in% target_groups)) next
  
  start <- group_lines[i] + 2
  end <- ifelse(i == length(group_lines), length(trimmed_lines), group_lines[i + 1] - 1)
  
  group_asvs <- trimmed_lines[start:end]
  
  parsed <- tibble(
    line = group_asvs,
    ASV = str_extract(line, "^ASV\\.\\d+"),
    stat = as.numeric(str_extract(line, "(?<=\\s)\\d+\\.\\d+")),
    pval = as.numeric(str_extract(line, "\\d\\.\\d+(?=\\s\\*+)")),
    Group = group_name
  ) %>% filter(!is.na(ASV))
  
  asv_list[[length(asv_list) + 1]] <- parsed
}

# Step 4: Combine results into a dataframe
indicator_df <- bind_rows(asv_list)

# Step 5: Join with taxonomy table (adjust filename/column if needed)
taxonomy <- read_csv("sample_type_indicator_asvs_with_genus.csv")

merged_df <- left_join(indicator_df, taxonomy, by = c("ASV" = "Original_ASV"))

# Step 6: Summarize for plotting
plot_df <- merged_df %>%
  filter(!is.na(Genus)) %>%
  group_by(Group, Genus) %>%
  summarise(
    Count = n(),
    AvgStat = mean(stat),
    .groups = "drop"
  )

# Step 7: Keep top 20 most represented genera
plot_df_top20 <- plot_df  # keep all genera


# Step 8: Plot
library(ggplot2)

ggplot(plot_df_top20, aes(x = Group, y = Genus, size = Count, color = AvgStat)) +
  geom_point(alpha = 0.75) +
  scale_size_continuous(range = c(2, 10)) +
  scale_color_viridis_c() +
  theme_minimal() +
  labs(
    title = "All Indicator Genera by Plant Type",
    x = "Plant Type",
    y = "Genus",
    size = "Number of ASVs",
    color = "Mean Stat Value"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(color = "grey90")
  )

ggsave("indicator_bubble_plot_plant_type_ALL.png", width = 10, height = 8, dpi = 600, units = "in")
