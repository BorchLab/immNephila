# Compute pairwise Wasserstein distances across a cohort

Compute pairwise Wasserstein distances across a cohort

## Usage

``` r
cohort_ot_matrix(
  distributions,
  cost_matrix,
  method = c("sinkhorn", "exact"),
  epsilon = 0.01,
  parallel = FALSE,
  n_cores = 2
)
```

## Arguments

- distributions:

  Named list of probability distributions.

- cost_matrix:

  Shared cost matrix.

- method:

  `"sinkhorn"` or `"exact"`.

- epsilon:

  Entropic regularization.

- parallel:

  Use parallel computation?

- n_cores:

  Number of cores.

## Value

A symmetric distance matrix of class `"dist"`.
