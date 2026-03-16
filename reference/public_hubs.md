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
#>   name degree betweenness  pagerank           cdr3_aa count
#> 1    1     93           0 0.0106383 CASAPQFKSMLLAWTQF     1
#> 2    2     93           0 0.0106383 CASAPQFCSMLLAWTQF     1
#> 3    3     93           0 0.0106383 CASAQQFKSMLLAWTQF     1
#> 4    4     93           0 0.0106383 CASRGRMFSTTVCGGGF     1
#> 5    5     93           0 0.0106383 CASRGRGFSTYVCGGGF     1
```
