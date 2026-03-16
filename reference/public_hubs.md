# Identify hub nodes in a network

Find highly connected nodes with degree above a threshold.

## Usage

``` r
public_hubs(graph, min_degree = NULL, top_n = 20, return_subgraph = FALSE)
```

## Arguments

- graph:

  An igraph object.

- min_degree:

  Minimum degree to qualify as a hub. If NULL, defaults to mean + 2\*SD
  of the degree distribution.

- top_n:

  Maximum number of hubs to return (sorted by degree).

- return_subgraph:

  Logical. If TRUE, also return the induced subgraph of hubs.

## Value

A data.frame of hub nodes with columns: `name`, `degree`, `betweenness`,
`pagerank`, and any available vertex attributes (`cdr3_aa`, `v_gene`,
`count`).

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
public_hubs(g, top_n = 5)
#>   name degree  betweenness   pagerank         cdr3_aa count
#> 1    8      7 0.0011687705 0.01882029 CASRCLNKACCMQCF     1
#> 2   13      6 0.0004675082 0.01606359 CASRCVNKACCMQCF     1
#> 3   15      6 0.0004675082 0.01606359 CASRCLNKADCMQCF     1
#> 4   16      6 0.0032725573 0.03706919 CASCLFLTTFDQQAF     1
#> 5   10      5 0.0000000000 0.01331018 CASRCLNKACCMCCF     1
```
