# Multi-resolution PAGA feature extraction

Run PAGA at multiple resolutions and extract topological features at
each level.

## Usage

``` r
multires_paga_features(
  graph,
  resolutions = c(0.05, 0.5, 5),
  method = c("leiden", "louvain"),
  objective = c("cpm", "modularity"),
  threshold = 1,
  seed = 42
)
```

## Arguments

- graph:

  An igraph object from [`build_network()`](build_network.md).

- resolutions:

  Numeric vector of resolution parameters.

- method:

  Community detection method.

- objective:

  Optimization objective for Leiden.

- threshold:

  PAGA connectivity threshold.

- seed:

  Random seed.

## Value

A named list of class `"immNephila_multires"` with one element per
resolution plus `hierarchical_consistency` and `resolution_stability`.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
mr <- multires_paga_features(g, resolutions = c(0.05, 0.5))
```
