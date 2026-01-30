install.packages('ggraph')

library(ggraph)
library(tidygraph)

set_graph_style(plot_margin = margin(1,1,1,1))
graph <- as_tbl_graph(highschool)

# Not specifying the layout - defaults to "auto"
ggraph(graph) + 
  geom_edge_link(aes(colour = factor(year))) + 
  geom_node_point()


ggraph(graph, layout = 'kk') + 
  geom_edge_link(aes(colour = factor(year))) + 
  geom_node_point()


# An arc diagram
ggraph(graph, layout = 'linear') + 
  geom_edge_arc(aes(colour = factor(year)))



graph <- tbl_graph(flare$vertices, flare$edges)
set.seed(1)
ggraph(graph, 'circlepack', weight = size) + 
  geom_node_circle(aes(fill = depth), size = 0.25, n = 50) + 
  coord_fixed()



set.seed(1)
ggraph(graph, 'circlepack', weight = size) + 
  geom_edge_link() + 
  geom_node_point(aes(colour = depth)) +
  coord_fixed()



ggraph(graph, 'cactustree') + 
  geom_node_circle(aes(fill = depth), size = 0.25) + 
  coord_fixed()



importFrom <- match(flare$imports$from, flare$vertices$name)
importTo <- match(flare$imports$to, flare$vertices$name)

ggraph(graph, 'cactustree') + 
  geom_node_circle(aes(fill = depth), 
                   size = 0.25, 
                   alpha = 0.2
  ) + 
  geom_conn_bundle(aes(colour = after_stat(index)),
                   data = get_con(importFrom, importTo),
                   edge_alpha = 0.25
  ) +
  theme(legend.position = "none") +
  coord_fixed()


gr <- tbl_graph(flare$vertices, flare$edges) |> 
  mutate(class = stringr::str_match(name, "flare\\.(\\w+)")[,2])
from <- match(flare$imports$from, flare$vertices$name)
to <- match(flare$imports$to, flare$vertices$name)

ggraph(gr, 'cactustree', scale_factor = 0.5) + 
  geom_node_circle(aes(fill = class), colour = NA, alpha = 0.3, show.legend = FALSE) + 
  geom_conn_bundle(aes(alpha = after_stat(index)), data = get_con(from, to)) + 
  scale_edge_alpha(range = c(0.1, 0.5), guide = 'none') + 
  coord_fixed()