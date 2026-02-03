library(tidyverse)
library(BioNERO)
library(ggraph)
library(tidygraph)
library(igraph)

# Read and filter data
grn <- read.table("isogenic_scminer.txt", header = TRUE, sep = "\t")

grn_filtered <- grn %>%
  filter(p.value < 0.05)

grn_visio <- grn_filtered %>%
  select(source, target)

# Find GRN hubs
grn_hubs <- get_hubs_grn(grn_visio)

# Get top 20 hubs
top_hubs <- grn_hubs$Gene[1:20]

# Filter to keep only edges FROM top hubs
grn_hub_only <- grn_visio %>%
  filter(source %in% top_hubs)

# Create network with clustering
net <- as_tbl_graph(grn_hub_only, directed = TRUE) %>%
  mutate(
    is_hub = name %in% top_hubs,
    degree = centrality_degree(mode = "out")
  ) %>%
  convert(to_undirected) %>%
  mutate(cluster = as.factor(group_louvain()))

# Faceted visualization by cluster - cleaned up
ggraph(net, layout = "stress") +
  geom_edge_link(alpha = 0.3, color = "gray60") +
  geom_node_point(aes(color = cluster, shape = is_hub, size = degree)) +
  geom_node_text(aes(label = ifelse(is_hub, name, "")), 
                 repel = TRUE, 
                 size = 2.3,  # Smaller text
                 fontface = "bold",
                 max.overlaps = Inf,
                 min.segment.length = 0,
                 box.padding = 0.3,  # Reduce padding to minimize overlap
                 point.padding = 0.3) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("Target", "Hub gene"), name = "Type") +
  scale_size_continuous(range = c(1, 6)) +
  scale_color_brewer(palette = "Set3", name = "Leiden Cluster") +
  guides(size = "none") +  # Remove Degree legend
  facet_nodes(~cluster, scales = "free") +
  theme_graph() +
  theme(legend.position = "bottom")