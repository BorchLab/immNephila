# Compute Wasserstein distance between two repertoire distributions

Compute Wasserstein distance between two repertoire distributions

## Usage

``` r
repertoire_wasserstein(
  dist_a,
  dist_b,
  cost_matrix,
  method = c("sinkhorn", "exact"),
  epsilon = 0.01,
  max_iter = 1000,
  return_plan = FALSE
)
```

## Arguments

- dist_a, dist_b:

  Probability distributions from
  [`map_repertoire_distribution()`](map_repertoire_distribution.md).

- cost_matrix:

  Transport cost matrix from
  [`compute_graph_distances()`](compute_graph_distances.md).

- method:

  `"sinkhorn"` (fast approximation) or `"exact"`.

- epsilon:

  Entropic regularization for Sinkhorn.

- max_iter:

  Maximum Sinkhorn iterations.

- return_plan:

  If TRUE, return optimal coupling matrix.

## Value

A list with `distance` and optionally `plan`.

## Examples

``` r
# See vignette for full OT pipeline example
```
