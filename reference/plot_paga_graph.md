# Plot a PAGA graph

Plot a PAGA graph

## Usage

``` r
plot_paga_graph(
  paga_graph,
  color_by = "size",
  node_size_by = "size",
  edge_width_by = "connectivity",
  layout = "fr",
  show_labels = TRUE,
  label_by = "community_id",
  title = NULL,
  min_edge_connectivity = NULL
)
```

## Arguments

- paga_graph:

  An igraph object representing a PAGA graph from
  [`build_paga_graph()`](build_paga_graph.md).

- color_by:

  Vertex attribute for node coloring. Default `"size"`.

- node_size_by:

  Vertex attribute for node sizing. Default `"size"`.

- edge_width_by:

  Edge attribute for edge width. Default `"connectivity"`.

- layout:

  Graph layout algorithm.

- show_labels:

  Logical. Show node labels?

- label_by:

  Vertex attribute for labels.

- title:

  Plot title.

- min_edge_connectivity:

  Minimum connectivity to show an edge.

## Value

A ggraph object.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE,
                   verbose = FALSE)
comm <- detect_communities(g, resolution = 1.0)
pg <- build_paga_graph(g, comm$membership)
plot_paga_graph(pg)
```
