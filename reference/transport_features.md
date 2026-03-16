# Extract features from transport result

Extract features from transport result

## Usage

``` r
transport_features(transport_result, ref_graph = NULL, membership = NULL)
```

## Arguments

- transport_result:

  Output of [`longitudinal_transport()`](longitudinal_transport.md).

- ref_graph:

  Optional reference graph.

- membership:

  Optional community assignments.

## Value

Named numeric vector of transport features.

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
transport_features(lt)
#>    total_wasserstein  persistent_fraction short_range_fraction 
#>            0.8936170            0.1063830            1.0000000 
#>  long_range_fraction         flow_entropy             max_flow 
#>            0.0000000           12.2323448            0.0106383 
#>       n_active_flows 
#>         7570.0000000 
```
