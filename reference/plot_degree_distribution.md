# Plot degree distribution

Plot degree distribution

## Usage

``` r
plot_degree_distribution(
  graph,
  log_scale = TRUE,
  fit_power_law = FALSE,
  title = NULL
)
```

## Arguments

- graph:

  An igraph object.

- log_scale:

  Logical. Use log-log scale?

- fit_power_law:

  Logical. Overlay a power-law fit?

- title:

  Plot title.

## Value

A ggplot object.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
if (FALSE) plot_degree_distribution(g) # \dontrun{}
```
