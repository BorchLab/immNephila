# Plot edge weight distribution

Plot edge weight distribution

## Usage

``` r
plot_edge_weight_distribution(graph, bins = 50, title = NULL)
```

## Arguments

- graph:

  An igraph object with weighted edges.

- bins:

  Number of histogram bins.

- title:

  Plot title.

## Value

A ggplot object.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, weight_mode = "weighted", threshold = 0.15,
                   filter_v = FALSE, verbose = FALSE)
if (FALSE) plot_edge_weight_distribution(g) # \dontrun{}
```
