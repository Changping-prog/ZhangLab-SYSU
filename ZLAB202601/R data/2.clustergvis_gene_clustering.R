library(ClusterGVis)

setwd("E:xxx")

# Input an expression matrix containing standardized expression values
gene_exp <- read.table(
  "xxx.tsv",
  header = TRUE,
  row.names = 1
)

# Because the Trinity matrix contains many rows,
# use the annotated genes as a list to filter the matrix
query_genes <- readLines("xxx.txt")

# Select rows present in both the expression matrix and the gene list
filtered_gene_exp <- gene_exp[
  rownames(gene_exp) %in% query_genes,
]

# markgene <- read.table("C:\\xxx.txt", header = TRUE)

# markgene$GENE <- gsub(
#   "model",
#   "TU",
#   as.character(markgene$GENE)
# )

group_list <- list(
  "LP_tad_fupi" = c(
    "LP_tad_fupi_rep1",
    "LP_tad_fupi_rep2",
    "LP_tad_fupi_rep3"
  ),
  "LP_2L_fupi" = c(
    "LP_2L_fupi_rep1",
    "LP_2L_fupi_rep2",
    "LP_2L_fupi_rep3"
  ),
  "LP_4L_fupi" = c(
    "LP_4L_fupi_rep1",
    "LP_4L_fupi_rep2",
    "LP_4L_fupi_rep3"
  ),
  "LP_adult_fupi" = c(
    "LP_adult_fupi_rep1",
    "LP_adult_fupi_rep2",
    "LP_adult_fupi_rep3"
  )
)

# Ensure that sample names match the groups
for (group_name in names(group_list)) {
  group_list[[group_name]] <- intersect(
    group_list[[group_name]],
    colnames(filtered_gene_exp)
  )
}

# Calculate the mean value for each group in every row
group_means <- data.frame(
  row.names = rownames(filtered_gene_exp)
)

for (group_name in names(group_list)) {
  group_samples <- group_list[[group_name]]

  if (length(group_samples) > 0) {
    group_means[[group_name]] <- rowMeans(
      filtered_gene_exp[, group_samples, drop = FALSE],
      na.rm = TRUE
    )
  } else {
    # Fill with NA if no samples are available for the group
    group_means[[group_name]] <- NA
  }
}

# Export group_means as a tab-delimited text file
# write.table(
#   group_means,
#   file = "LP_beipi_group_means.txt",
#   sep = "\t",
#   quote = FALSE,
#   row.names = TRUE,
#   col.names = NA
# )

# Inspect the result
print(group_means)

getClusters(group_means)
data(exps)

getClusters(exp = group_means)

# Perform clustering with Mfuzz
cm <- clusterData(
  exp = group_means,
  cluster.method = "mfuzz",
  m = 1.25,
  cluster.num = 10
)

# Perform clustering with k-means
ck <- clusterData(
  exp = group_means,
  cluster.method = "kmeans",
  cluster.num = 10
)

# Extract the clustering results
wide_res <- ck$wide.res
write.csv(
  wide_res,
  "LP_fupi_FPKM_cluster_results_ck.csv",
  row.names = FALSE
)

# Add the cluster assignments to the expression matrix
# output_table <- data.frame(
#   Gene = rownames(group_means),
#   Cluster = cluster_assignments,
#   group_means
# )

# Export the clustering and expression results
# write.csv(
#   output_table,
#   "cluster_results.csv",
#   row.names = FALSE
# )

visCluster(
  object = ck,
  plot.type = "line"
)

visCluster(
  object = ck,
  # markGenes = markgene,
  plot.type = "heatmap"
)

# markGenes <- as.list(unique(markgene$GENE))

pdf(
  "LP_beipi_cluster.pdf",
  height = 10,
  width = 6
)
visCluster(
  object = ck,
  plot.type = "both",
  column_names_rot = 45
)
dev.off()

pdf(
  "LP_fupi_cluster_FPKM_Addbox.pdf",
  height = 15,
  width = 6
)
visCluster(
  object = ck,
  plot.type = "both",
  column_names_rot = 45,
  add.box = TRUE
)
dev.off()
