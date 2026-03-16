# Plot transport plan on a network

Visualize the optimal transport coupling on the network or PAGA graph.

## Usage

``` r
plot_transport(
  transport_result,
  ref_graph = NULL,
  paga_graph = NULL,
  membership = NULL,
  top_flows = 20,
  min_flow = NULL,
  layout = "fr",
  title = NULL
)
```

## Arguments

- transport_result:

  Output of [`longitudinal_transport()`](longitudinal_transport.md).

- ref_graph:

  Reference graph (igraph).

- paga_graph:

  Optional PAGA graph for coarse-grained visualization.

- membership:

  Optional community assignments.

- top_flows:

  Number of top flows to display.

- min_flow:

  Minimum flow magnitude to display.

- layout:

  Graph layout algorithm.

- title:

  Plot title.

## Value

A ggraph object.
