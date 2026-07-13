# Load required libraries
library(phyloseq)
library(ggraph)
library(igraph)
library(tidyverse)
library(viridis)
library(tidygraph)

# Step 1: Load the phyloseq object
physeq <- readRDS("phyloseq_object.rds")

# Step 2: Aggregate data at the Phylum level
ps_phylum <- tax_glom(physeq, taxrank = "Phylum")

# Step 3: Extract OTU abundance and taxonomy data
otu_abundance <- as.data.frame(otu_table(ps_phylum))
tax_table_data <- as.data.frame(tax_table(ps_phylum))

# Ensure row names match between abundance and taxonomy data
otu_abundance$TaxaID <- rownames(otu_abundance)
otu_abundance$Phylum <- tax_table_data$Phylum[match(rownames(otu_abundance), rownames(tax_table_data))]

# Step 4: Calculate total abundance per OTU (summing only numeric columns)
numeric_cols <- sapply(otu_abundance, is.numeric)
otu_abundance$Abundance <- rowSums(otu_abundance[, numeric_cols], na.rm = TRUE)

# Remove OTUs with missing Phylum
otu_abundance <- otu_abundance[!is.na(otu_abundance$Phylum), ]

# Step 5: Select the top 100 most abundant OTUs (or all if fewer than 100)
top_otus <- otu_abundance %>%
  arrange(desc(Abundance)) %>%
  head(100) %>%
  pull(TaxaID)

# Step 6: Filter the phyloseq object to retain only the selected OTUs
filtered_ps <- prune_taxa(top_otus, ps_phylum)

# Step 7: Convert the filtered phylogenetic tree to a tidygraph object
tree_graph <- as_tbl_graph(phy_tree(filtered_ps))

# Step 8: Merge abundance and taxonomy data with tree nodes.
# For tip nodes (whose 'name' appears in otu_abundance$TaxaID) assign corresponding values;
# For internal nodes, assign default values.
tree_graph <- tree_graph %>%
  mutate(
    Phylum = if_else(name %in% otu_abundance$TaxaID,
                     as.character(otu_abundance$Phylum[match(name, otu_abundance$TaxaID)]),
                     "Internal"),
    Abundance = if_else(name %in% otu_abundance$TaxaID,
                        as.numeric(otu_abundance$Abundance[match(name, otu_abundance$TaxaID)]),
                        0.1)
  )

# Step 9: Ensure every node has a nonzero Abundance (weight)
tree_graph <- tree_graph %>%
  mutate(Abundance = if_else(is.na(Abundance) | Abundance == 0, 0.1, Abundance))

# Step 10: Assign depth levels using node_distance_to (distance from root node 1)
tree_graph <- tree_graph %>%
  mutate(depth = node_distance_to(1))

# Step 11: Define colors for each Phylum.
# Extract unique Phylum values from the node data using tidygraph's activate(nodes)
unique_phyla <- tree_graph %>% 
  activate(nodes) %>% 
  as_tibble() %>% 
  pull(Phylum) %>% 
  unique()
phylum_colors <- viridis(length(unique_phyla), option = "D")
names(phylum_colors) <- unique_phyla

p <- ggraph(tree_graph, layout = "circlepack") + 
  # 1️⃣ Render Internal Nodes as Large Transparent Background Circles
  geom_node_circle(aes(size = Abundance),
                   fill = "transparent", color = "black", alpha = 0.4) + 
  # 2️⃣ Render Phylum Nodes with Distinct Colors & Borders
  geom_node_circle(aes(fill = ifelse(Phylum == "Internal", "white", Phylum), 
                       color = Phylum, size = Abundance), 
                   alpha = 1, linewidth = 0.3)  +
  # 3️⃣ Add Labels Only to the Largest Nodes per Phylum
  geom_node_label(aes(label = ifelse(Abundance > quantile(Abundance, 0.1), Phylum, "")),  # Only large circles get labels
                  color = "black", 
                  size = 2,
                  fontface = "bold" ) +  
  # 4️⃣ Set Color Scale for Phylum Nodes (Keep Internal Nodes White)
  scale_fill_manual(values = c(phylum_colors, "white" = "white")) +
  scale_color_manual(values = phylum_colors) +  # Ensure bubble borders get the same colors
  # 5️⃣ Adjust Bubble Size Scaling for Better Hierarchical Representation
  scale_size_continuous(range = c(5, 15)) +
  # 6️⃣ Apply Clean Theme and Remove Legend
  theme_void() +
  theme(legend.position = "none") +
  # 7️⃣ Improve Title Placement
  labs(title = "MapTree Chart of Top 100 Most Abundant OTUs")
# Step 14: Display the Improved Visualization
print(p)
