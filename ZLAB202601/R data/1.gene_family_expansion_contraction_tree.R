################
# Draw a phylogenetic tree with pie charts for gene family expansion and contraction
################

# ===================================================================
# 1. Load required packages
# ===================================================================
library(dplyr)
library(ggtree)
library(ggplot2)
library(treeio)
library(ggtreeExtra)
library(tidyr)
library(ggimage)
library(ggnewscale) # This package is no longer required

# ===================================================================
# 2. Set the working directory and input filenames
# ===================================================================
setwd("D:\\xxx")
tree_file <- "xxx.tre"
gene_data_file <- "xxx.tsv"

# ===================================================================
# 3. Read and prepare the data
# ===================================================================
tree_data <- treeio::read.mcmctree(tree_file)
tree_data@data <- tree_data@data %>%
  rename(HPD95 = `0.95HPD`)

gene_counts <- read.table(
  gene_data_file,
  header = TRUE,
  sep = "\t"
)

gene_counts_long <- gene_counts %>%
  pivot_longer(
    cols = c("expansion", "contraction"),
    names_to = "type",
    values_to = "count"
  )

node_labels_data <- gene_counts %>%
  mutate(
    expansion_label = paste0("+", expansion),
    contraction_label = paste0("/-", contraction)
  )

# ===================================================================
# 4. Calculate axis coordinates and create the reusable base tree
# ===================================================================
max_time <- max(tree_data@data$reltime, na.rm = TRUE)
scaling_factor <- 100
custom_labels <- c("0", "-50", "-100", "-150", "-200")
custom_values <- as.numeric(custom_labels)
custom_breaks <- custom_values / scaling_factor + max_time

p_base <- ggtree(tree_data) +
  # Use 'linewidth' instead of 'size' to avoid a deprecation warning
  # geom_range(
  #   range = "HPD95",
  #   color = "salmon",
  #   alpha = 0.8,
  #   linewidth = 2
  # ) +
  geom_tree(color = "black") +

  # --- Core modification 1 ---
  # Reduce the offset from 0.8 to 0.1 to shorten the line
  # between each species label and the end of the tree
  geom_tiplab(
    align = TRUE,
    size = 4,
    offset = 0.1
  ) +
  scale_x_continuous(
    name = NULL,
    breaks = custom_breaks,
    labels = custom_labels
  ) +
  theme_classic() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 12),
    plot.margin = margin(10, 30, 10, 10),
    legend.position = "right",
    legend.box = "vertical"
  ) +

  # --- Core modification 2 ---
  # Adjust the right limit of xlim to reduce empty space
  # and make the tree appear wider
  coord_cartesian(
    xlim = c(-0.1, max_time + 1.5),
    clip = "off"
  )

# ===================================================================
# 5. Generate plot 1: two-color numeric labels
# ===================================================================
p_plot1 <- p_base %<+% node_labels_data +
  # With the modern aes() syntax, variables can be referenced directly
  geom_text(
    aes(label = expansion_label, color = "Expansion"),
    hjust = 1,
    vjust = -0.7,
    size = 2.5,
    fontface = "bold"
  ) +
  geom_text(
    aes(label = contraction_label, color = "Contraction"),
    hjust = 0,
    vjust = -0.7,
    size = 2.5,
    fontface = "bold"
  ) +
  scale_color_manual(
    name = "Gene Family Change",
    values = c(
      "Expansion" = "#E64B35",
      "Contraction" = "#4DBBD5"
    ),
    labels = c("Expansion", "Contraction")
  )

print(p_plot1)

ggsave(
  "plot1_text_labels_adjusted.pdf",
  plot = p_plot1,
  width = 11,
  height = 7
)

ggsave(
  "plot1_text_labels_adjusted.png",
  plot = p_plot1,
  width = 11,
  height = 7,
  dpi = 300
)

# ===================================================================
# 6. Generate plot 2: use geom_subview to position pie charts precisely
# ===================================================================

# --- Step 1: Create a list of independent ggplot pie chart objects ---
gene_counts_long <- gene_counts %>%
  pivot_longer(
    cols = c("expansion", "contraction"),
    names_to = "type",
    values_to = "count"
  )

# Obtain all node IDs
nodes_to_plot <- unique(gene_counts$node)

# Use lapply to create the list of pie charts
list_of_pies <- lapply(nodes_to_plot, function(node_id) {
  node_data <- gene_counts_long %>%
    filter(node == node_id)

  # Do not create a pie chart when both expansion and contraction are zero
  if (sum(node_data$count) == 0) {
    return(NULL)
  }

  # Create a ggplot pie chart object
  p_pie <- ggplot(
    node_data,
    aes(x = "", y = count, fill = type)
  ) +
    geom_bar(
      stat = "identity",
      width = 1,
      color = "white",
      linewidth = 0.2
    ) +
    coord_polar("y", start = 0) +
    scale_fill_manual(
      values = c(
        "expansion" = "#E64B35",
        "contraction" = "#4DBBD5"
      )
    ) +
    theme_void() +
    theme(legend.position = "none")

  return(p_pie)
})

# Name the list and remove null entries; this is required for matching later
names(list_of_pies) <- nodes_to_plot
list_of_pies <- list_of_pies[!sapply(list_of_pies, is.null)]

# --- Steps 2 and 3: Prepare the data frame for geom_subview ---

# Extract node coordinates from the base tree layout
tree_layout <- p_base$data

# Create a dedicated annotation data frame
pie_data <- tree_layout %>%
  # Keep only nodes for which a pie chart was created
  filter(node %in% as.numeric(names(list_of_pies))) %>%
  # Add a list-column containing the corresponding ggplot objects
  mutate(
    pie_chart = list_of_pies[as.character(node)]
  )

# --- Step 4: Add pie charts with geom_subview ---
p_plot2_final <- p_base +
  ggimage::geom_subview(
    data = pie_data,
    aes(
      x = x,
      y = y,
      subview = pie_chart
    ),
    width = 0.7,
    height = 0.7
  ) +
  # Add one unified legend manually
  scale_fill_manual(
    name = "Gene Family Change",
    values = c(
      "expansion" = "#E64B35",
      "contraction" = "#4DBBD5"
    ),
    labels = c("Expansion", "Contraction"),
    guide = "legend"
  )

# Print and save the final figure
print(p_plot2_final)

ggsave(
  "plot2_final_pie_chart_tree.pdf",
  plot = p_plot2_final,
  width = 11,
  height = 7
)

ggsave(
  "plot2_final_pie_chart_tree.png",
  plot = p_plot2_final,
  width = 11,
  height = 7,
  dpi = 300
)

# ===================================================================
# 7. Generate plot 3: colored rich-text labels on the left
# ===================================================================

# --- Step 0: Load the ggtext package ---
# Run install.packages("ggtext") first if it is not installed
library(ggtext)

# --- Step 1: Prepare a data frame containing HTML-formatted labels ---
# Define colors matching those used in the pie charts
color_expansion <- "#E64B35"
color_contraction <- "#4DBBD5"

# Regenerate node_labels_data
node_labels_data <- gene_counts %>%
  mutate(
    # Create a new column containing HTML-style colored labels
    # <span style='color:...;'>...</span> applies color to the text
    richtext_label = paste0(
      "<span style='color:", color_expansion, ";'>+", expansion, "</span>",
      " / ",
      "<span style='color:", color_contraction, ";'>-", contraction, "</span>"
    )
  )

# --- Step 2: Draw the figure ---
# Associate the annotation data with the base tree
p_plot3_final <- p_base %<+% node_labels_data +
  # Add the same pie chart layer used in plot 2
  ggimage::geom_subview(
    data = pie_data,
    aes(
      x = x,
      y = y,
      subview = pie_chart
    ),
    width = 0.7,
    height = 0.7
  ) +
  # Use ggtext::geom_richtext for colored rich-text labels
  geom_richtext(
    aes(label = richtext_label),

    # --- Positioning and styling ---
    hjust = 1.3, # Values greater than 1 shift the label left from the node
    vjust = 0.2, # Vertical alignment
    size = 3,    # Font size

    # --- Remove the background and border ---
    fill = NA,
    label.color = NA
  ) +
  # Create a legend for pie chart fills; the same colors represent text colors
  scale_fill_manual(
    name = "Gene Family Change",
    values = c(
      "expansion" = color_expansion,
      "contraction" = color_contraction
    ),
    labels = c("Expansion", "Contraction"),
    guide = "legend"
  )

# Print and save the final figure
print(p_plot3_final)

ggsave(
  "plot3_final_richtext_labels.pdf",
  plot = p_plot3_final,
  width = 11,
  height = 7,
  dpi = 600
)

