# Detect communities in a network

Wrapper around Leiden/Louvain/walktrap community detection with
immNephila-specific defaults.

## Usage

``` r
detect_communities(
  graph,
  method = c("leiden", "louvain", "walktrap"),
  resolution = 1,
  objective = c("cpm", "modularity"),
  n_iterations = 10,
  seed = 42
)
```

## Arguments

- graph:

  An igraph object (typically from
  [`build_network()`](build_network.md)).

- method:

  Community detection algorithm: `"leiden"` (default), `"louvain"`, or
  `"walktrap"`.

- resolution:

  Resolution parameter for Leiden/Louvain. Higher values produce more
  communities. Typical ranges for TCR networks: Level 1 (0.01-0.1),
  Level 2 (0.5-2.0), Level 3 (5.0-20.0).

- objective:

  Optimization objective for Leiden: `"cpm"` (Constant Potts Model) or
  `"modularity"`. CPM has absolute density interpretation and is better
  for cross-patient comparison.

- n_iterations:

  Number of Leiden iterations.

- seed:

  Random seed for reproducibility.

## Value

A named list of class `"immNephila_communities"` with elements:
`membership`, `n_communities`, `modularity`, `sizes`, `method`,
`resolution`, `objective`.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
comm <- detect_communities(g, resolution = 1.0)
comm
#> immNephila Communities
#> ------------------------- 
#> Method: leiden 
#> Resolution: 1 
#> Communities: 94 
#> Modularity: -0.02 
#> Sizes: 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, ...
```
