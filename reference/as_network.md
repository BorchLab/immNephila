# Convert an edge list to an igraph object

Convert an edge list to an igraph object

## Usage

``` r
as_network(
  edge_list,
  vertex_data = NULL,
  weight_mode = c("binary", "weighted"),
  directed = FALSE
)
```

## Arguments

- edge_list:

  A data.frame or data.table with at least `from` and `to` columns
  (integer indices or character names).

- vertex_data:

  Optional data.frame of vertex attributes. Must contain a `name`
  column.

- weight_mode:

  Edge weighting mode (`"binary"` or `"weighted"`).

- directed:

  Logical. Create a directed graph? Default FALSE.

## Value

An undirected igraph object.

## Examples

``` r
el <- data.frame(from = c("A", "B"), to = c("B", "C"), weight = c(1, 1))
g <- as_network(el)
```
