# Compare topological features between networks

Compare topological features between networks

## Usage

``` r
compare_networks(
  ...,
  graphs = NULL,
  metrics = c("basic", "degree", "clustering", "centrality", "community"),
  test = c("none", "permutation"),
  n_perm = 1000
)
```

## Arguments

- ...:

  igraph objects to compare.

- graphs:

  Alternatively, a named list of igraph objects.

- metrics:

  Character vector of metric categories.

- test:

  Statistical test: `"none"` or `"permutation"`.

- n_perm:

  Number of permutations if `test = "permutation"`.

## Value

A data.frame with one row per network and columns for each metric.

## Examples

``` r
data(nephila_example)
s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
compare_networks(g1, g2, metrics = "basic")
#>     network n_nodes n_edges density n_components largest_component_fraction
#> 1 network_1      94    4371       1            1                          1
#> 2 network_2      73    2628       1            1                          1
#>   mean_degree median_degree degree_entropy
#> 1          93            93              0
#> 2          72            72              0
```
