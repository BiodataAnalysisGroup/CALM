# ------------------------------------------------------------
# Dummy GRN generation + cactus-tree bundled visualisation
# ------------------------------------------------------------
# install.packages(c("tidygraph", "ggraph", "dplyr", "stringr", "igraph"))

library(tidygraph)
library(ggraph)
library(dplyr)
library(stringr)

set.seed(42)

# ------------------------------------------------------------
# 1) Create dummy GRN nodes
# ------------------------------------------------------------
modules <- list(
  ModuleA = 10,
  ModuleB = 8,
  ModuleC = 12,
  ModuleD = 7,
  ModuleE = 9
)

# TF per module
tfs <- paste0("GRN.", names(modules), ".TF")

# Gene nodes per module
genes <- unlist(
  lapply(names(modules), function(m) {
    paste0("GRN.", m, ".Gene", sprintf("%02d", 1:modules[[m]]))
  })
)

vertices <- tibble(
  name = c(tfs, genes)
)

# ------------------------------------------------------------
# 2) Create dummy GRN edges
# ------------------------------------------------------------

edges <- list()

# TF → genes (intra-module regulation)
for (m in names(modules)) {
  tf <- paste0("GRN.", m, ".TF")
  g  <- paste0("GRN.", m, ".Gene", sprintf("%02d", 1:modules[[m]]))
  
  edges[[m]] <- tibble(
    from   = tf,
    to     = g,
    weight = runif(length(g), 0.4, 1.0),
    sign   = sample(c("+", "-"), length(g), replace = TRUE)
  )
}

edges <- bind_rows(edges)

# TF → TF (inter-module crosstalk)
tf_edges <- expand.grid(
  from = tfs,
  to   = tfs,
  stringsAsFactors = FALSE
) |>
  filter(from != to) |>
  sample_frac(0.35) |>
  mutate(
    weight = runif(n(), 0.3, 0.8),
    sign   = sample(c("+", "-"), n(), replace = TRUE)
  )

# TF → genes across modules
cross_edges <- tibble(
  from   = sample(tfs, 20, replace = TRUE),
  to     = sample(genes, 20),
  weight = runif(20, 0.2, 0.7),
  sign   = sample(c("+", "-"), 20, replace = TRUE)
)

edges <- bind_rows(edges, tf_edges, cross_edges)

# ------------------------------------------------------------
# 3) Build tidygraph object
# ------------------------------------------------------------
gr <- tbl_graph(nodes = vertices, edges = edges, directed = TRUE) |>
  mutate(
    # extract module name for colouring
    class = str_match(name, "GRN\\.(\\w+)\\.[^\\.]+$")[,2],
    is_tf = str_detect(name, "\\.TF$")
  )

# get_con() requires numeric indices
from <- match(edges$from, vertices$name)
to   <- match(edges$to,   vertices$name)

# ------------------------------------------------------------
# 4) Plot: cactus-tree + bundled edges
# ------------------------------------------------------------
ggraph(gr, layout = "cactustree", scale_factor = 0.5) +
  
  # Module “blobs”
  geom_node_circle(
    aes(fill = class),
    colour = NA,
    alpha = 0.30,
    show.legend = FALSE
  ) +
  
  # Bundled regulatory edges
  geom_conn_bundle(
    data = get_con(from, to),
    aes(alpha = after_stat(index)),
    colour = "black"
  ) +
  
  scale_edge_alpha(range = c(0.08, 0.45), guide = "none") +
  coord_fixed()

