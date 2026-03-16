# Filter a network by vertex/edge criteria

Subset a network by degree, V gene, count, or component membership.

## Usage

``` r
filter_network(
  graph,
  min_degree = NULL,
  max_degree = NULL,
  v_genes = NULL,
  min_count = NULL,
  keep_largest_component = FALSE
)
```

## Arguments

- graph:

  An igraph object.

- min_degree:

  Minimum node degree to retain.

- max_degree:

  Maximum node degree to retain.

- v_genes:

  Character vector of V genes to keep.

- min_count:

  Minimum clonotype count to retain.

- keep_largest_component:

  Logical. If TRUE, retain only the largest connected component.

## Value

A new igraph object with preserved attributes.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
g_filt <- filter_network(g, min_degree = 2)
```
