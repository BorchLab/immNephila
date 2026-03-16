# Summarize network topology

Compute comprehensive topological summary statistics from an immNephila
network.

## Usage

``` r
summarize_network(
  graph,
  metrics = c("basic", "degree", "clustering", "centrality", "community"),
  community_method = c("leiden", "louvain", "walktrap"),
  resolution = 1,
  normalize_by_size = TRUE
)
```

## Arguments

- graph:

  An igraph object (typically from
  [`build_network()`](build_network.md)).

- metrics:

  Character vector of metric categories to compute: `"basic"`,
  `"degree"`, `"clustering"`, `"centrality"`, `"community"`.

- community_method:

  Community detection algorithm for community metrics: `"leiden"`,
  `"louvain"`, or `"walktrap"`.

- resolution:

  Resolution parameter for Leiden/Louvain.

- normalize_by_size:

  Logical. If TRUE, normalize metrics by network size (log(n_nodes)
  correction).

## Value

A named list of class `"immNephila_summary"` with metric categories as
elements.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
s <- summarize_network(g, metrics = "basic")
s
#> immNephila Network Summary
#> ------------------------------ 
#> Nodes: 94 
#> Edges: 77 
#> Density: 0.0176 
#> Components: 39 
#> Mean degree: 1.64 
```
