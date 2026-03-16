# Plot transport plan on a network

Visualize the optimal transport coupling on the network or PAGA graph.

## Usage

``` r
plot_transport(
  transport_result,
  ref_graph = NULL,
  paga_graph = NULL,
  membership = NULL,
  top_flows = 20,
  min_flow = NULL,
  layout = "fr",
  title = NULL
)
```

## Arguments

- transport_result:

  Output of [`longitudinal_transport()`](longitudinal_transport.md).

- ref_graph:

  Reference graph (igraph).

- paga_graph:

  Optional PAGA graph for coarse-grained visualization.

- membership:

  Optional community assignments.

- top_flows:

  Number of top flows to display.

- min_flow:

  Minimum flow magnitude to display.

- layout:

  Graph layout algorithm.

- title:

  Plot title.

## Value

A ggraph object.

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
plot_transport(lt, ref_graph = rg)
#> Error in data.frame(from = rownames(plan)[plan_idx[, 1]], to = colnames(plan)[plan_idx[,     2]], flow = plan[plan_idx]): arguments imply differing number of rows: 0, 20
```
