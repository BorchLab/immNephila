# Plot a TCR sequence-similarity network

Plot a TCR sequence-similarity network

## Usage

``` r
plot_network(
  graph,
  color_by = NULL,
  size_by = "degree",
  layout = "fr",
  edge_alpha = 0.3,
  node_size_range = c(1, 6),
  show_labels = FALSE,
  max_nodes = 5000,
  highlight_hubs = FALSE,
  title = NULL
)
```

## Arguments

- graph:

  An igraph object from [`build_network()`](build_network.md).

- color_by:

  Vertex attribute name to map to node color. NULL for uniform color.

- size_by:

  Vertex attribute or `"degree"` to map to node size.

- layout:

  Graph layout algorithm name (e.g., `"fr"`, `"kk"`, `"stress"`).

- edge_alpha:

  Edge transparency (0-1).

- node_size_range:

  Numeric vector of length 2, min/max node sizes.

- show_labels:

  Logical. Show node name labels?

- max_nodes:

  Maximum nodes to display. If exceeded, samples the largest connected
  component with a warning.

- highlight_hubs:

  Logical. Highlight hub nodes?

- title:

  Plot title.

## Value

A ggplot/ggraph object.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
if (FALSE) plot_network(g) # \dontrun{}
```
