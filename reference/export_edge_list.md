# Export network as edge list

Export network as edge list

## Usage

``` r
export_edge_list(graph, path, format = c("csv", "tsv"))
```

## Arguments

- graph:

  An igraph object.

- path:

  Output file path.

- format:

  Output format: `"csv"` or `"tsv"`.

## Value

The file path (invisibly).

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
tmp <- tempfile(fileext = ".csv")
export_edge_list(g, tmp)
```
