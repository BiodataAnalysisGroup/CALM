library(tidyverse)
library(BioNERO)
library(ggraph)
library(tidygraph)
library(igraph)

# Read and filter data
#grn <- read.table("isogenic_scminer.txt", header = TRUE, sep = "\t")
grn <- read.table("AST23_scminer.txt", header = TRUE, sep = "\t")


grn_filtered <- grn %>%
  filter(p.value < 0.05)

grn_visio <- grn_filtered %>%
  select(source, target)

# Create full network
net_full <- as_tbl_graph(grn_visio, directed = TRUE)

# Calculate comprehensive network metrics
net_full <- net_full %>%
  mutate(
    # Centrality measures
    degree_out = centrality_degree(mode = "out"),
    degree_in = centrality_degree(mode = "in"),
    degree_all = centrality_degree(mode = "all"),
    betweenness = centrality_betweenness(directed = TRUE),
    closeness = centrality_closeness(mode = "all"),
    eigenvector = centrality_eigen(),
    pagerank = centrality_pagerank()
  )

# Convert to undirected for clustering
net_full_undirected <- net_full %>%
  convert(to_undirected) %>%
  mutate(
    cluster = as.factor(group_louvain()),
    # Local clustering coefficient
    local_clustering = local_transitivity()
  )

# Print network summary statistics
cat("=== NETWORK SUMMARY ===\n")
cat("Total nodes:", vcount(as.igraph(net_full)), "\n")
cat("Total edges:", ecount(as.igraph(net_full)), "\n")
cat("Network density:", edge_density(as.igraph(net_full)), "\n")
cat("Number of clusters (Louvain):", 
    net_full_undirected %>% as_tibble() %>% pull(cluster) %>% n_distinct(), "\n")

# Global metrics
g <- as.igraph(net_full_undirected)
cat("Global clustering coefficient:", transitivity(g, type = "global"), "\n")
cat("Average path length:", mean_distance(g), "\n")
cat("Diameter:", diameter(g), "\n")

# Degree distribution statistics
cat("\n=== DEGREE DISTRIBUTION ===\n")
degree_stats <- net_full %>%
  as_tibble() %>%
  summarise(
    mean_out = mean(degree_out),
    median_out = median(degree_out),
    max_out = max(degree_out),
    mean_in = mean(degree_in),
    median_in = median(degree_in),
    max_in = max(degree_in)
  )
print(degree_stats)

# Top nodes by different centrality measures
cat("\n=== TOP 10 NODES BY CENTRALITY ===\n")
top_nodes <- net_full %>%
  as_tibble() %>%
  arrange(desc(betweenness)) %>%
  select(name, degree_out, degree_in, betweenness, pagerank) %>%
  head(10)
print(top_nodes)




# Full network with clustering
ggraph(net_full_undirected, layout = "fr") +
  geom_edge_link(alpha = 0.1, color = "gray80", width = 0.2) +
  geom_node_point(aes(color = cluster, size = degree_all), alpha = 0.7) +
  scale_size_continuous(range = c(0.5, 8), name = "Degree") +
  scale_color_brewer(palette = "Set3", name = "Cluster") +
  theme_graph() +
  theme(legend.position = "right") +
  labs(title = "Full GRN - Colored by Cluster")







# Find hubs
grn_hubs <- get_hubs_grn(grn_visio)
top_hubs <- grn_hubs$Gene[1:20]

net_full_viz <- net_full_undirected %>%
  mutate(
    is_top_hub = name %in% top_hubs,
    node_type = case_when(
      degree_all > quantile(degree_all, 0.95) ~ "Hub (top 5%)",
      degree_all > quantile(degree_all, 0.75) ~ "High degree",
      TRUE ~ "Regular"
    )
  )

ggraph(net_full_viz, layout = "fr", niter = 2000) +
  geom_edge_link(alpha = 0.05, color = "gray85", width = 0.2) +
  geom_node_point(aes(color = node_type, size = degree_all), alpha = 0.6) +
  geom_node_text(aes(label = ifelse(is_top_hub, name, "")),
                 repel = TRUE, size = 2.5, fontface = "bold",
                 max.overlaps = 20) +
  scale_color_manual(
    values = c("Hub (top 5%)" = "#E41A1C", "High degree" = "#377EB8", "Regular" = "gray70"),
    name = "Node Type"
  ) +
  scale_size_continuous(range = c(0.3, 8), name = "Degree") +
  theme_graph() +
  theme(legend.position = "right") +
  labs(title = "Full GRN - Hub Structure")





library(patchwork)

# Degree distribution plots
p1 <- net_full %>%
  as_tibble() %>%
  ggplot(aes(x = degree_out)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
  scale_x_log10() +
  labs(title = "Out-degree Distribution", 
       x = "Out-degree (log scale)", y = "Count") +
  theme_minimal()

p2 <- net_full %>%
  as_tibble() %>%
  ggplot(aes(x = degree_in)) +
  geom_histogram(bins = 50, fill = "coral", alpha = 0.7) +
  scale_x_log10() +
  labs(title = "In-degree Distribution",
       x = "In-degree (log scale)", y = "Count") +
  theme_minimal()

p3 <- net_full %>%
  as_tibble() %>%
  ggplot(aes(x = degree_out, y = degree_in)) +
  geom_point(alpha = 0.3, color = "purple") +
  geom_smooth(method = "lm", se = FALSE, color = "red") +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Out-degree vs In-degree",
       x = "Out-degree (log)", y = "In-degree (log)") +
  theme_minimal()

p4 <- net_full %>%
  as_tibble() %>%
  ggplot(aes(x = betweenness)) +
  geom_histogram(bins = 50, fill = "darkgreen", alpha = 0.7) +
  scale_x_log10() +
  labs(title = "Betweenness Distribution",
       x = "Betweenness (log scale)", y = "Count") +
  theme_minimal()

(p1 | p2) / (p3 | p4)




# Analyze cluster sizes and properties
cluster_summary <- net_full_undirected %>%
  as_tibble() %>%
  group_by(cluster) %>%
  summarise(
    n_nodes = n(),
    mean_degree = mean(degree_all),
    mean_betweenness = mean(betweenness),
    mean_clustering = mean(local_clustering, na.rm = TRUE)
  ) %>%
  arrange(desc(n_nodes))

print(cluster_summary)

# Visualize cluster sizes
ggplot(cluster_summary, aes(x = reorder(cluster, -n_nodes), y = n_nodes, fill = cluster)) +
  geom_col() +
  scale_fill_brewer(palette = "Set3") +
  labs(title = "Cluster Size Distribution",
       x = "Cluster", y = "Number of Nodes") +
  theme_minimal() +
  theme(legend.position = "none")



# Find nodes with highest betweenness (bridges between clusters)
bridges <- net_full %>%
  as_tibble() %>%
  arrange(desc(betweenness)) %>%
  select(name, degree_out, degree_in, betweenness, pagerank) %>%
  head(20)

cat("\n=== TOP 20 BRIDGE NODES (Betweenness) ===\n")
print(bridges)

# Find master regulators (high out-degree, low in-degree)
master_regulators <- net_full %>%
  as_tibble() %>%
  filter(degree_out > quantile(degree_out, 0.9)) %>%
  arrange(desc(degree_out)) %>%
  select(name, degree_out, degree_in, betweenness) %>%
  head(20)

cat("\n=== TOP 20 MASTER REGULATORS ===\n")
print(master_regulators)

# Find highly regulated genes (high in-degree)
highly_regulated <- net_full %>%
  as_tibble() %>%
  arrange(desc(degree_in)) %>%
  select(name, degree_out, degree_in) %>%
  head(20)

cat("\n=== TOP 20 HIGHLY REGULATED GENES ===\n")
print(highly_regulated)


# Export full node metrics
node_metrics <- net_full_undirected %>%
  as_tibble() %>%
  select(name, degree_out, degree_in, degree_all, betweenness, 
         closeness, eigenvector, pagerank, cluster, local_clustering)

#write.csv(node_metrics, "grn_node_metrics_isogenic.csv", row.names = FALSE)

write.csv(node_metrics, "grn_node_metrics_ast23.csv", row.names = FALSE)

# Export cluster summary
#write.csv(cluster_summary, "grn_cluster_summary_isogenic.csv", row.names = FALSE)

write.csv(cluster_summary, "grn_cluster_summary_ast23.csv", row.names = FALSE)

cat("\nMetrics exported to CSV files!\n")





# Layout clusters separately, then arrange clusters
library(graphlayouts)

# Calculate cluster positions first
net_full_undirected <- net_full %>%
  convert(to_undirected) %>%
  mutate(cluster = as.factor(group_louvain()))

# This layout treats each cluster as a super-node
ggraph(net_full_undirected, layout = "stress", bbox = 50) +
  geom_edge_link(alpha = 0.02, color = "gray90", width = 0.1) +
  geom_node_point(aes(color = cluster, size = degree_all), alpha = 0.5) +
  scale_size_continuous(range = c(0.2, 5)) +
  scale_color_brewer(palette = "Set3") +
  guides(size = "none") +
  theme_graph() +
  theme(legend.position = "right") +
  labs(title = "Full GRN - Cluster-Based Layout")



# Large Graph Layout - designed for networks with thousands of nodes
ggraph(net_full_undirected, layout = "lgl") +
  geom_edge_link(alpha = 0.02, color = "gray90", width = 0.1) +
  geom_node_point(aes(color = cluster, size = degree_all), alpha = 0.5) +
  scale_size_continuous(range = c(0.2, 5)) +
  scale_color_brewer(palette = "Set3") +
  guides(size = "none") +
  theme_graph() +
  labs(title = "Full GRN - LGL Layout")



# Sometimes a matrix is better than a network diagram for dense networks
library(ComplexHeatmap)
library(circlize)

# Create adjacency matrix for top hubs
top_hub_edges <- grn_visio %>%
  filter(source %in% top_hubs)

# Get unique nodes
all_nodes <- unique(c(top_hub_edges$source, top_hub_edges$target))

# Create adjacency matrix
adj_matrix <- matrix(0, 
                     nrow = length(top_hubs), 
                     ncol = length(all_nodes),
                     dimnames = list(top_hubs, all_nodes))

for(i in 1:nrow(top_hub_edges)) {
  src <- top_hub_edges$source[i]
  tgt <- top_hub_edges$target[i]
  if(src %in% top_hubs) {
    adj_matrix[src, tgt] <- 1
  }
}

# Plot heatmap
Heatmap(adj_matrix, 
        name = "Regulation",
        col = c("white", "steelblue"),
        show_column_names = FALSE,
        row_title = "Hub Genes",
        column_title = "Target Genes",
        cluster_rows = TRUE,
        cluster_columns = TRUE)



# Best compromise: moderate filtering + cluster layout
# Keep nodes with degree > median
median_degree <- median(net_full_undirected %>% pull(degree_all))

net_filtered <- net_full_undirected %>%
  filter(degree_all >= median_degree)

# Get edges between these nodes
filtered_nodes <- net_filtered %>% as_tibble() %>% pull(name)
grn_filtered_edges <- grn_visio %>%
  filter(source %in% filtered_nodes & target %in% filtered_nodes)

net_clean <- as_tbl_graph(grn_filtered_edges, directed = TRUE) %>%
  convert(to_undirected) %>%
  mutate(
    cluster = as.factor(group_louvain()),
    degree = centrality_degree(mode = "all")
  )

ggraph(net_clean, layout = "fr", niter = 3000) +
  geom_edge_link(alpha = 0.1, color = "gray75", width = 0.3) +
  geom_node_point(aes(color = cluster, size = degree), alpha = 0.7) +
  scale_size_continuous(range = c(0.5, 8)) +
  scale_color_brewer(palette = "Set3", name = "Cluster") +
  guides(size = "none") +
  theme_graph() +
  theme(legend.position = "right") +
  labs(title = "Filtered GRN - Above Median Degree")



library(tidyverse)
library(BioNERO)
library(ggraph)
library(tidygraph)
library(igraph)

# Read and filter data

grn_filtered <- grn %>%
  filter(p.value < 0.05)

grn_visio <- grn_filtered %>%
  select(source, target)

# Create network
net_full <- as_tbl_graph(grn_visio, directed = TRUE) %>%
  mutate(
    degree_out = centrality_degree(mode = "out"),
    degree_in = centrality_degree(mode = "in"),
    degree_all = centrality_degree(mode = "all")
  )

# Basic Sugiyama layout
ggraph(net_full, layout = "sugiyama") +
  geom_edge_link(alpha = 0.1, color = "gray70",
                 arrow = arrow(length = unit(1.5, 'mm'), type = "closed")) +
  geom_node_point(aes(color = degree_out, size = degree_out), alpha = 0.6) +
  scale_color_gradient(low = "lightblue", high = "darkred", name = "Out-degree") +
  scale_size_continuous(range = c(0.5, 6)) +
  guides(size = "none") +
  theme_graph() +
  labs(title = "GRN - Sugiyama Hierarchical Layout")


