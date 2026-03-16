# Compute graph-based distance matrix

Compute the cost matrix for optimal transport from graph shortest paths.

## Usage

``` r
compute_graph_distances(
  ref_graph,
  method = c("shortest_path", "diffusion"),
  coarse = FALSE,
  membership = NULL,
  max_dist = Inf,
  sparse = TRUE
)
```

## Arguments

- ref_graph:

  Reference graph or PAGA graph.

- method:

  Distance method: `"shortest_path"` or `"diffusion"`.

- coarse:

  If TRUE, compute on PAGA graph level.

- membership:

  Community assignments (required if `coarse = TRUE`).

- max_dist:

  Maximum distance; farther pairs set to this value.

- sparse:

  If TRUE, return sparse Matrix.

## Value

A distance matrix for use as transport cost matrix.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
dm <- compute_graph_distances(g, sparse = FALSE)
dim(dm)
#> [1] 94 94
```
