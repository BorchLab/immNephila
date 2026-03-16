# Export network to GraphML format

Export network to GraphML format

## Usage

``` r
export_graphml(graph, path, include_attributes = TRUE)
```

## Arguments

- graph:

  An igraph object.

- path:

  Output file path (should end in `.graphml`).

- include_attributes:

  Logical. Include vertex/edge attributes?

## Value

The file path (invisibly).

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
tmp <- tempfile(fileext = ".graphml")
export_graphml(g, tmp)
```
