library(tidyverse)
library(phyloseq)

# Assume `ps` is the phyloseq object and `faprotax_table` is the FAPROTAX wide table (data.frame or matrix).
faprotax_df <- read.csv(paste(betapath,"/FAPROTAX.csv",sep = ""), row.names = 1)
# 1. Extract ASV abundances in long format with sample metadata
asv_abundances <- psmelt(ps) %>%  # Convert phyloseq object to long tibble
  select(OTU, Sample, Abundance, category = Category)  # Keep only relevant columns (adjust 'category' if named differently)

# 2. Reshape FAPROTAX table to long format for ASV-function relationships
faprotax_long <- faprotax_df %>%
  as.data.frame() %>%
  rownames_to_column(var = "ASV") %>%           # Preserve ASV IDs in a column
  pivot_longer(cols = -ASV, names_to = "Function", values_to = "has_function") %>%
  filter(has_function == 1) %>%                 # Keep only functions present (value 1)
  select(ASV, Function)                         # We no longer need the has_function column

# 3. Join ASV abundances with their functions
func_abund_long <- asv_abundances %>%
  inner_join(faprotax_long, by = c("OTU" = "ASV"))

# 4. Sum abundances by sample and function
func_abund_sample <- func_abund_long %>%
  group_by(Sample, category, Function) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

# Peek at the result (first few rows)
head(func_abund_sample)
#>   Sample    category    Function               Abundance
#> 1 Sample1   GroupA      nitrification          150
#> 2 Sample1   GroupA      sulfur_oxidation       80
#> 3 Sample1   GroupA      ...                    ...
#> 4 Sample2   GroupB      nitrification          200
#> 5 Sample2   GroupB      sulfur_oxidation       0
#> 6 Sample2   GroupB      ...                    ...
func_abund_category <- func_abund_sample %>%
  group_by(category, Function) %>%
  summarise(mean_abundance = mean(Abundance), .groups = "drop") %>%
  # Fill in missing category-function pairs with 0 (if a function not observed in a category)
  complete(category, Function, fill = list(mean_abundance = 0))

# 6. Plot the bar chart of raw function abundances by category
library(ggplot2)
bar_plot <- ggplot(func_abund_category, aes(x = Function, y = mean_abundance, fill = category)) +
  geom_col(position = "dodge") +
  labs(x = "Microbial function", y = "Mean raw abundance per sample", fill = "Category") +
  theme_bw(base_size = 12) + coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # rotate x labels if needed for readability

# Display the bar plot
bar_plot

# 7. Define baseline (reference) category for comparisons
func_abund_sample$category <- factor(func_abund_sample$category)  # ensure it's a factor
baseline <- levels(func_abund_sample$category)[1]                 # take the first level as baseline (e.g., "GroupA")

# 8. Compute mean differences and 95% CI for each function vs baseline
# We'll do pairwise t-tests for baseline vs each other category
comparisons <- setdiff(levels(func_abund_sample$category), baseline)

# Initialize an empty data frame to collect results
diff_results <- data.frame(Function = character(),
                           comparison = character(),
                           diff = numeric(),
                           conf.low = numeric(),
                           conf.high = numeric(),
                           p_value = numeric(),
                           stringsAsFactors = FALSE)

for(func in unique(func_abund_sample$Function)) {
  func_data <- filter(func_abund_sample, Function == func)
  base_vals <- func_data %>% filter(category == baseline) %>% pull(Abundance)
  
  for(cat in comparisons) {
    other_vals <- func_data %>% filter(category == cat) %>% pull(Abundance)
    
    ttest <- t.test(other_vals, base_vals)
    
    diff_mean <- mean(other_vals) - mean(base_vals)
    ci_lower <- ttest$conf.int[1]
    ci_upper <- ttest$conf.int[2]
    p_val <- ttest$p.value
    
    diff_results <- rbind(diff_results, data.frame(
      Function = func,
      comparison = paste(cat, "vs", baseline),
      diff = diff_mean,
      conf.low = ci_lower,
      conf.high = ci_upper,
      p_value = p_val
    ))
  }
}

# Check the first few rows
head(diff_results)
#>    Function          comparison    diff      conf.low    conf.high
#> 1  nitrification    GroupB vs GroupA  5.2       1.1          9.3
#> 2  nitrification    GroupC vs GroupA -3.8      -7.5          0.1
#> 3  sulfur_oxidation GroupB vs GroupA  0.5      -0.2          1.2
#> 4  sulfur_oxidation GroupC vs GroupA  1.7       0.8          2.6
#> 5  ...              ...             ...        ...          ...
diff_results <- diff_results %>%
  mutate(signif_label = case_when(
    p_value < 0.001 ~ "***",
    p_value < 0.01  ~ "**",
    p_value < 0.05  ~ "*",
    TRUE            ~ ""
  ))
# 9. Plot the forest plot of mean differences
# 9. Create a forest plot with significance labels
forest_plot <- ggplot(diff_results, aes(x = diff, y = Function, color = comparison)) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high),
                  position = position_dodge(width = 0.6),
                  shape = 16, fatten = 1, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed") +  # FIXED HERE
  geom_text(aes(label = signif_label), hjust = -0.5, size = 5) +  # Add p-value stars
  labs(x = "Difference in mean abundance (Group vs Baseline)", 
       y = "Microbial function", color = "Comparison") +
  theme_bw(base_size = 12)

# Show the plot
forest_plot
library(patchwork)
combined_plot <- bar_plot + forest_plot + plot_layout(ncol = 2)

# Show the combined plot
combined_plot

############################## remove label ##############################################
library(ggplot2)
library(dplyr)
library(patchwork)

# ---- Step 1: Compute Function Order Based on Abundance ----
func_order <- func_abund_category %>%
  group_by(Function) %>%
  summarise(total_mean_abundance = sum(mean_abundance), .groups = "drop") %>%
  arrange(desc(total_mean_abundance)) %>%  # Sort in descending order
  pull(Function)  # Extract function names in sorted order

# ---- Step 2: Apply This Order to Both DataFrames ----
func_abund_category$Function <- factor(func_abund_category$Function, levels = func_order)
diff_results$Function <- factor(diff_results$Function, levels = func_order)

# ---- Step 3: Plot Bar Chart of Function Abundance ----
bar_plot <- ggplot(func_abund_category, aes(x = Function, y = mean_abundance, fill = category)) +
  geom_col(position = "dodge") +
  labs(x = "Microbial function", y = "Mean raw abundance per sample", fill = "Category") +
  theme_bw(base_size = 12) + 
  coord_flip() +  # Keep horizontal bars
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate x labels if needed

# ---- Step 4: Plot Forest Plot with Significance Labels ----
forest_plot <- ggplot(diff_results, aes(x = diff, y = Function, color = comparison)) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high),
                  position = position_dodge(width = 0.6),
                  shape = 16, fatten = 1, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed") +  # Reference line at zero
  geom_text(aes(label = signif_label), hjust = -0.5, size = 5) +  # Add p-value stars
  labs(x = "Difference in mean abundance (Group vs Baseline)", 
       y = "", color = "Comparison") +
  theme_bw(base_size = 12)

# ---- Step 5: Combine the Two Plots Side by Side ----
combined_plot <- bar_plot + forest_plot + plot_layout(ncol = 2)

# Show the combined plot
combined_plot

library(ggplot2)
library(dplyr)
library(patchwork)

# ---- Step 1: Compute Function Order Based on Abundance ----
func_order <- func_abund_category %>%
  group_by(Function) %>%
  summarise(total_mean_abundance = sum(mean_abundance), .groups = "drop") %>%
  arrange(desc(total_mean_abundance)) %>%  # Sort in descending order
  pull(Function)  # Extract function names in sorted order

# ---- Step 2: Apply This Order to Both DataFrames ----
func_abund_category$Function <- factor(func_abund_category$Function, levels = func_order)
diff_results$Function <- factor(diff_results$Function, levels = func_order)

# ---- Step 3: Plot Bar Chart of Function Abundance (Keeps Function Labels) ----
bar_plot <- ggplot(func_abund_category, aes(x = Function, y = mean_abundance, fill = category)) +
  geom_col(position = "dodge") +
  labs(x = "Microbial function", y = "Mean raw abundance per sample", fill = "Category") +
  theme_bw(base_size = 12) + 
  coord_flip() +  # Keep horizontal bars
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate x labels if needed

# ---- Step 4: Plot Forest Plot (REMOVE Function Labels) ----
forest_plot <- ggplot(diff_results, aes(x = diff, y = Function, color = comparison)) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high),
                  position = position_dodge(width = 0.6),
                  shape = 16, fatten = 1, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed") +  # Reference line at zero
  geom_text(aes(label = signif_label), hjust = -0.5, size = 5) +  # Add p-value stars
  labs(x = "Difference in mean abundance", 
       y = NULL, color = "Comparison") +  # REMOVE Y-AXIS LABEL (Function names)
  theme_bw(base_size = 12) +
  theme(axis.text.y = element_blank(),  # REMOVE FUNCTION LABELS FROM Y-AXIS
        axis.ticks.y = element_blank())

# ---- Step 5: Combine the Two Plots Side by Side ----
combined_plot <- bar_plot + forest_plot + plot_layout(ncol = 2)

# Show the combined plot
combined_plot

################################## place the legend #########################################################""
library(ggplot2)
library(dplyr)
library(patchwork)

# ---- Step 1: Compute Function Order Based on Abundance ----
func_order <- func_abund_category %>%
  group_by(Function) %>%
  summarise(total_mean_abundance = sum(mean_abundance), .groups = "drop") %>%
  arrange(desc(total_mean_abundance)) %>%  # Sort in descending order
  pull(Function)  # Extract function names in sorted order

# ---- Step 2: Apply This Order to Both DataFrames ----
func_abund_category$Function <- factor(func_abund_category$Function, levels = func_order)
diff_results$Function <- factor(diff_results$Function, levels = func_order)

# ---- Step 3: Plot Bar Chart (Remove Legend) ----
bar_plot <- ggplot(func_abund_category, aes(x = Function, y = mean_abundance, fill = category)) +
  geom_col(position = "dodge") +
  labs(x = "Microbial function", y = "Mean raw abundance per sample", fill = "Category") +
  theme_bw(base_size = 12) + 
  coord_flip() +  # Keep horizontal bars
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")  # REMOVE LEGEND FROM BAR PLOT

# ---- Step 4: Plot Forest Plot (Keep Legend) ----
forest_plot <- ggplot(diff_results, aes(x = diff, y = Function, color = comparison)) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high),
                  position = position_dodge(width = 0.6),
                  shape = 16, fatten = 1, size = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed") +  # Reference line at zero
  geom_text(aes(label = signif_label), hjust = -0.5, size = 5) +  # Add p-value stars
  labs(x = "Difference in mean abundance", 
       y = NULL, color = "Comparison") +  # REMOVE FUNCTION LABELS FROM Y-AXIS
  theme_bw(base_size = 12) +
  theme(axis.text.y = element_blank(),  # REMOVE FUNCTION LABELS FROM Y-AXIS
        axis.ticks.y = element_blank(),
        legend.position = "right")  # LEGEND STAYS ON RIGHT SIDE

# ---- Step 5: Combine the Two Plots Side by Side ----
combined_plot <- bar_plot + forest_plot + plot_layout(ncol = 2, guides = "collect") & theme(legend.position = "right")

# Show the combined plot
combined_plot
# Construct the full file path dynamically
file_name <- paste0(path, "/FAPROTAX_Functional_Comparison/","FAPROTAX_Functional_Comparison.png")

# Save the combined plot
ggsave(file_name, plot = combined_plot, width = 12, height = 6, dpi = 300)
