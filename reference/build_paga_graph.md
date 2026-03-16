# Build a coarse-grained PAGA graph

Construct a graph where each node is a community and edges represent
inter-community connectivity exceeding a threshold.

## Usage

``` r
build_paga_graph(
  graph,
  membership,
  connectivity = NULL,
  threshold = 1,
  node_sizes = TRUE,
  aggregate_attributes = TRUE
)
```

## Arguments

- graph:

  The original fine-resolution igraph object.

- membership:

  Community assignments (integer vector).

- connectivity:

  Pre-computed PAGA connectivity matrix. If NULL, computed internally.

- threshold:

  Minimum connectivity to include an edge. Default 1.0 (above random
  expectation).

- node_sizes:

  If TRUE, set node sizes proportional to community sizes.

- aggregate_attributes:

  If TRUE, aggregate vertex attributes from the fine graph.

## Value

An igraph object (the PAGA graph).

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
comm <- detect_communities(g, resolution = 1.0)
pg <- build_paga_graph(g, comm$membership)
```
