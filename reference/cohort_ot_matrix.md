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

## Examples

``` r
data(nephila_example)
rg <- build_reference_graph(nephila_example, threshold = 0.15,
                            filter_v = FALSE, verbose = FALSE)
cm <- compute_graph_distances(rg, sparse = FALSE)
samples <- c("patient_01_pre", "patient_02_pre")
dists <- lapply(samples, function(s) {
    sub <- nephila_example[nephila_example$sample_id == s, ]
    map_repertoire_distribution(sub, rg)
})
names(dists) <- samples
ot_mat <- cohort_ot_matrix(dists, cm)
```
