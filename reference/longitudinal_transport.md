# Longitudinal transport analysis

Compute Wasserstein distance between two timepoints and decompose the
transport plan into persistent, short-range, and long-range components.

## Usage

``` r
longitudinal_transport(
  pre_dist,
  post_dist,
  cost_matrix,
  method = c("sinkhorn", "exact"),
  epsilon = 0.01,
  decompose = TRUE,
  short_range_threshold = NULL
)
```

## Arguments

- pre_dist, post_dist:

  Probability distributions at two timepoints.

- cost_matrix:

  Transport cost matrix.

- method:

  OT method.

- epsilon:

  Sinkhorn regularization.

- decompose:

  If TRUE, decompose transport into components.

- short_range_threshold:

  Graph distance cutoff. If NULL, defaults to median pairwise distance.

## Value

A list of class `"immNephila_transport"`.
