# Read a network from file

Read a network from file

## Usage

``` r
read_network(path, format = c("graphml", "csv", "rds"))
```

## Arguments

- path:

  File path to read.

- format:

  File format: `"graphml"`, `"csv"`, or `"rds"`.

## Value

An igraph object.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
tmp <- tempfile(fileext = ".graphml")
export_graphml(g, tmp)
g2 <- read_network(tmp, format = "graphml")
```
