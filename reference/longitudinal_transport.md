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

## Examples

``` r
data(nephila_example)
rg <- build_reference_graph(nephila_example, threshold = 0.15,
                            filter_v = FALSE, verbose = FALSE)
cm <- compute_graph_distances(rg, sparse = FALSE)
pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]
d_pre <- map_repertoire_distribution(pre, rg)
d_post <- map_repertoire_distribution(post, rg)
lt <- longitudinal_transport(d_pre, d_post, cm)
lt
#> immNephila Transport Result
#> ------------------------------ 
#> Total Wasserstein cost: 0.8936 
#> Persistent fraction: 0.106 
#> Short-range fraction: 1 
#> Long-range fraction: 0 
```
