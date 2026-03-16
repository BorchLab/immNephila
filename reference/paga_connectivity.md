# Compute PAGA-style inter-community connectivity

For each pair of communities, compute the ratio of observed
inter-community edges to the expected count under a null model.

## Usage

``` r
paga_connectivity(
  graph,
  membership,
  expected_model = c("erdos_renyi", "configuration"),
  normalize = TRUE
)
```

## Arguments

- graph:

  An igraph object.

- membership:

  Integer vector of community assignments.

- expected_model:

  Null model: `"erdos_renyi"` or `"configuration"`.

- normalize:

  If TRUE, return observed/expected ratios. If FALSE, return raw counts.

## Value

A square matrix (n_communities x n_communities) of class
`"immNephila_paga_matrix"`.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
comm <- detect_communities(g, resolution = 1.0)
pc <- paga_connectivity(g, comm$membership)
```
