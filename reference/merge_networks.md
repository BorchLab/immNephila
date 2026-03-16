# Merge multiple networks

Combine networks from different samples/patients into a single graph.
Shared nodes (same CDR3 sequence) are unified.

## Usage

``` r
merge_networks(..., graphs = NULL, by = "cdr3_aa", union_edges = TRUE)
```

## Arguments

- ...:

  igraph objects to merge.

- graphs:

  Alternatively, a list of igraph objects.

- by:

  Vertex attribute to match for node unification. Default `"cdr3_aa"`.

- union_edges:

  Logical. If TRUE, include edges from all networks.

## Value

A merged igraph object.

## Examples

``` r
data(nephila_example)
s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
gm <- merge_networks(g1, g2)
```
