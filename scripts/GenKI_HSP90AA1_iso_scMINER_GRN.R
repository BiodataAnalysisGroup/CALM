library(tidyverse)
library(BioNERO)
library(ggraph)
library(tidygraph)
library(igraph)
library(viridis)

# ============================================================================
# CONFIGURATION: Change this to your dataset name
# ============================================================================
DATASET_NAME <- "isogenic"  # Change to "experimental" or any other name
# ============================================================================

# Read and filter data
grn <- read.table(paste0(DATASET_NAME, "_scminer.txt"), header = TRUE, sep = "\t")

# Filter by p-value < 0.05 AND keep MI column
grn_filtered <- grn %>%
  filter(p.value < 0.05) %>%
  select(source, target, MI, p.value)  # Keep MI and p.value for reference

# Your 119 genes of interest
genes_of_interest <- c(
  "HSP90AA1", "NNAT", "BNIP3", "SOX4", "KCNQ1OT1", "PGK1", "MAGEH1", "MT-CO1",
  "SCG2", "MT-ATP6", "MT-CO3", "MT-CYB", "MT-CO2", "DAD1", "MT-ND4", "IGFBP2",
  "MT-ND2", "NEFM", "LAPTM4A", "MT-ND3", "MT-ND1", "PEG10", "NSDHL", "MT-ND5",
  "BTG1", "TCF4", "PDIA3", "NFIB", "TMBIM6", "UBC", "SOX11", "FAM162A", "H3F3B",
  "LINC00461", "PRDX4", "PTN", "NEFL", "RPS27L", "PBX3", "CD63", "GPM6B", "MIAT",
  "H2AFZ", "HERPUD1", "PLK2", "RND3", "JUND", "MEST", "ZBTB20", "ENO1", "CHGB",
  "RPL34", "NR2F1", "ATP1B1", "PCP4", "CHD7", "TSPAN3", "VGF", "ARF4", "MDH1",
  "ENC1", "NR2F2", "MARCH1", "EIF1B", "GRIA2", "UFM1", "NRXN1", "RPS13", "RUNX1T1",
  "NEAT1", "INSM1", "TUBB2A", "TAC1", "NSG1", "CASK", "HSPA9", "FTH1", "SERPINE2",
  "SELENOS", "SYT11", "KRT10", "NFIA", "AHI1", "RIC3", "NREP", "TCF12", "CELF2",
  "AUTS2", "PNRC1", "GNG5", "BASP1", "TUBB2B", "CSRNP3", "FIGN", "ARHGAP21",
  "MIR124-2HG", "PCLO", "FSIP2", "UCHL1", "UBE2B", "SRGAP1", "SEC61B", "CDH2",
  "MAP1B", "CDH8", "SCG3", "SCN3B", "TOX3", "NUFIP2", "RPLP0", "CCND2", "SUCO",
  "NUCB2", "LINC00632", "GOLGB1", "SMC5", "CPE", "RGMB", "PCDH10"
)

# Filter network to only include edges where BOTH source AND target are in your gene list
grn_subset <- grn_filtered %>%
  filter(source %in% genes_of_interest & target %in% genes_of_interest)

cat("Dataset:", DATASET_NAME, "\n")
cat("Total edges among 119 genes (p < 0.05):", nrow(grn_subset), "\n")
cat("MI range:", min(grn_subset$MI), "to", max(grn_subset$MI), "\n\n")

# Create network with LOUVAIN clustering (better for sparse networks)
# Keep edge attributes (MI, p.value)
net <- as_tbl_graph(grn_subset, directed = TRUE) %>%
  mutate(
    degree_in = centrality_degree(mode = "in"),
    degree_out = centrality_degree(mode = "out"),
    degree_total = centrality_degree(mode = "all")
  ) %>%
  convert(to_undirected) %>%
  mutate(
    louvain_cluster = as.factor(group_louvain()),
    degree = centrality_degree()
  )

# Get connected genes
connected_genes <- net %>%
  as_tibble() %>%
  pull(name)

cat("Number of connected genes:", length(connected_genes), "\n\n")

# Get cluster information
cluster_info <- net %>%
  as_tibble() %>%
  group_by(louvain_cluster) %>%
  summarise(
    n_genes = n(),
    genes = list(name),
    .groups = "drop"
  ) %>%
  arrange(desc(n_genes))

cat("=== Louvain Cluster Summary ===\n")
print(cluster_info %>% select(louvain_cluster, n_genes))

# Save detailed cluster membership
cluster_details <- net %>%
  as_tibble() %>%
  select(gene = name, louvain_cluster, degree, degree_in, degree_out, degree_total) %>%
  arrange(louvain_cluster, desc(degree))

write_csv(cluster_details, paste0(DATASET_NAME, "_cluster_membership.csv"))
write_lines(sort(connected_genes), paste0(DATASET_NAME, "_connected_genes_list.txt"))

# Count number of clusters for color palette
n_clusters <- length(unique(cluster_info$louvain_cluster))
cat("\nNumber of Louvain clusters:", n_clusters, "\n")

# Create color palette
cluster_colors <- viridis::viridis(n_clusters, option = "turbo")

# Visualization 1: Full network - NO TEXT LABELS with MI-based edge width
p1 <- ggraph(net, layout = "fr") +
  geom_edge_link(aes(width = MI, alpha = MI), color = "gray70", 
                 arrow = arrow(length = unit(2, 'mm'), type = "closed"), 
                 end_cap = circle(3, 'mm')) +
  geom_node_point(aes(color = louvain_cluster, size = degree), alpha = 0.8) +
  scale_edge_width(range = c(0.3, 2), name = "MI") +
  scale_edge_alpha(range = c(0.2, 0.8), name = "MI") +
  scale_size_continuous(range = c(3, 10), name = "Degree") +
  scale_color_manual(values = cluster_colors, name = "Louvain Cluster") +
  labs(title = paste0("Gene Regulatory Network: ", DATASET_NAME),
       subtitle = paste0(length(connected_genes), " genes | ", 
                         nrow(grn_subset), " edges (p < 0.05) | ", 
                         n_clusters, " Louvain clusters | Edge width = MI")) +
  theme_graph() +
  theme(legend.position = "right",
        plot.title = element_text(size = 16, face = "bold"),
        plot.subtitle = element_text(size = 11))

ggsave(paste0(DATASET_NAME, "_grn_network_no_labels.png"), p1, width = 16, height = 12, dpi = 300)

# Visualization 2: WITH LABELS - PNG only
p2 <- ggraph(net, layout = "fr") +
  geom_edge_link(aes(width = MI, alpha = MI), color = "gray70", 
                 arrow = arrow(length = unit(2, 'mm'), type = "closed"), 
                 end_cap = circle(3, 'mm')) +
  geom_node_point(aes(color = louvain_cluster, size = degree), alpha = 0.8) +
  geom_node_text(aes(label = name), 
                 size = 2, repel = TRUE, max.overlaps = 30,
                 fontface = "bold") +
  scale_edge_width(range = c(0.3, 2), name = "MI") +
  scale_edge_alpha(range = c(0.2, 0.8), name = "MI") +
  scale_size_continuous(range = c(3, 10), name = "Degree") +
  scale_color_manual(values = cluster_colors, name = "Louvain Cluster") +
  labs(title = paste0("Gene Regulatory Network: ", DATASET_NAME),
       subtitle = paste0(n_clusters, " Louvain clusters | Edge width/opacity = MI")) +
  theme_graph() +
  theme(legend.position = "right")

ggsave(paste0(DATASET_NAME, "_grn_network_with_labels.png"), p2, width = 20, height = 18, dpi = 300)

# Visualization 3: Faceted by cluster (only show clusters with 3+ genes)
large_clusters <- cluster_info %>%
  filter(n_genes >= 3) %>%
  pull(louvain_cluster)

net_filtered <- net %>%
  filter(louvain_cluster %in% large_clusters)

if(nrow(net_filtered %>% as_tibble()) > 0) {
  p3 <- ggraph(net_filtered, layout = "stress") +
    geom_edge_link(aes(width = MI, alpha = MI), color = "gray60",
                   arrow = arrow(length = unit(2, 'mm'), type = "closed"),
                   end_cap = circle(2, 'mm')) +
    geom_node_point(aes(color = louvain_cluster, size = degree)) +
    geom_node_text(aes(label = name), 
                   repel = TRUE, 
                   size = 2.5,
                   fontface = "bold",
                   max.overlaps = Inf) +
    scale_edge_width(range = c(0.3, 1.5), name = "MI") +
    scale_edge_alpha(range = c(0.3, 0.8), name = "MI") +
    scale_size_continuous(range = c(2, 6)) +
    scale_color_manual(values = cluster_colors, name = "Louvain Cluster") +
    facet_nodes(~louvain_cluster, scales = "free") +
    labs(title = paste0("Gene Regulatory Network by Louvain Cluster: ", DATASET_NAME),
         subtitle = "Only clusters with 3+ genes | Edge width = MI") +
    theme_graph() +
    theme(legend.position = "bottom")
  
  ggsave(paste0(DATASET_NAME, "_grn_faceted_large_clusters.png"), p3, width = 18, height = 14, dpi = 300)
}

# Visualization 4: Cluster interaction matrix (weighted by MI)
edge_data <- net %>%
  activate(edges) %>%
  as_tibble()

node_data <- net %>%
  activate(nodes) %>%
  as_tibble() %>%
  mutate(node_id = row_number())

edge_clusters <- edge_data %>%
  left_join(node_data %>% select(node_id, from_cluster = louvain_cluster), 
            by = c("from" = "node_id")) %>%
  left_join(node_data %>% select(node_id, to_cluster = louvain_cluster), 
            by = c("to" = "node_id"))

# Count edges AND sum MI between clusters
cluster_interactions <- edge_clusters %>%
  group_by(from_cluster, to_cluster) %>%
  summarise(
    n_edges = n(),
    total_MI = sum(MI, na.rm = TRUE),
    avg_MI = mean(MI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  complete(from_cluster, to_cluster, fill = list(n_edges = 0, total_MI = 0, avg_MI = 0))

p4a <- ggplot(cluster_interactions, aes(x = from_cluster, y = to_cluster, fill = n_edges)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = n_edges), color = "black", fontface = "bold", size = 4) +
  scale_fill_gradient(low = "white", high = "darkblue", name = "# Edges") +
  labs(title = paste0("Cluster Interaction Matrix: ", DATASET_NAME, " (Edge Count)"),
       subtitle = "Number of edges between Louvain clusters",
       x = "Source Cluster", y = "Target Cluster") +
  theme_minimal() +
  theme(axis.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold"))

ggsave(paste0(DATASET_NAME, "_cluster_matrix_count.png"), p4a, width = 10, height = 8, dpi = 300)

# Matrix weighted by average MI
p4b <- ggplot(cluster_interactions %>% filter(avg_MI > 0), 
              aes(x = from_cluster, y = to_cluster, fill = avg_MI)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = round(avg_MI, 2)), color = "black", fontface = "bold", size = 3) +
  scale_fill_gradient(low = "lightyellow", high = "darkred", name = "Avg MI") +
  labs(title = paste0("Cluster Interaction Matrix: ", DATASET_NAME, " (Average MI)"),
       subtitle = "Average mutual information between Louvain clusters",
       x = "Source Cluster", y = "Target Cluster") +
  theme_minimal() +
  theme(axis.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold"))

ggsave(paste0(DATASET_NAME, "_cluster_matrix_MI.png"), p4b, width = 10, height = 8, dpi = 300)

# Print detailed cluster information
cat("\n=== Genes in each Louvain Cluster ===\n")
for(i in 1:min(10, nrow(cluster_info))) {
  cat("\n", strrep("=", 70), "\n", sep = "")
  cat("Cluster", cluster_info$louvain_cluster[i], 
      "(", cluster_info$n_genes[i], "genes):\n")
  cat(strrep("=", 70), "\n")
  cat(paste(sort(cluster_info$genes[[i]]), collapse = ", "), "\n")
}

if(nrow(cluster_info) > 10) {
  cat("\n... and", nrow(cluster_info) - 10, "more clusters\n")
}

# Summary statistics
cat("\n\n=== Network Summary Statistics ===\n")
cat("Dataset:", DATASET_NAME, "\n")
cat("Total genes in network:", length(connected_genes), "\n")
cat("Total edges (p < 0.05):", nrow(grn_subset), "\n")
cat("MI range:", round(min(grn_subset$MI), 3), "to", round(max(grn_subset$MI), 3), "\n")
cat("Number of Louvain clusters:", n_clusters, "\n")
cat("Largest cluster size:", max(cluster_info$n_genes), "genes\n")
cat("Average degree:", round(mean(cluster_details$degree), 2), "\n")
cat("Max degree:", max(cluster_details$degree), "\n")
cat("Gene with highest degree:", cluster_details$gene[which.max(cluster_details$degree)], 
    "(", max(cluster_details$degree), "connections)\n")

cat("\n=== Files Saved ===\n")
cat(paste0("- ", DATASET_NAME, "_connected_genes_list.txt\n"))
cat(paste0("- ", DATASET_NAME, "_cluster_membership.csv\n"))
cat(paste0("- ", DATASET_NAME, "_grn_network_no_labels.png (clean view, edge width = MI)\n"))
cat(paste0("- ", DATASET_NAME, "_grn_network_with_labels.png (with gene names, edge width = MI)\n"))
cat(paste0("- ", DATASET_NAME, "_grn_faceted_large_clusters.png (clusters with 3+ genes, edge width = MI)\n"))
cat(paste0("- ", DATASET_NAME, "_cluster_matrix_count.png (number of edges between clusters)\n"))
cat(paste0("- ", DATASET_NAME, "_cluster_matrix_MI.png (average MI between clusters)\n"))