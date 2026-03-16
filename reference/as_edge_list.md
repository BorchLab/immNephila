# Convert an igraph object to an edge list

Convert an igraph object to an edge list

## Usage

``` r
as_edge_list(graph)
```

## Arguments

- graph:

  An igraph object.

## Value

A data.table with edge attributes including `from` and `to`.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, verbose = FALSE)
el <- as_edge_list(g)
head(el)
#>      from     to   distance   v_gene weight
#>    <char> <char>      <num>   <char>  <num>
#> 1:      8      9 0.13333333 TRBV11-2      1
#> 2:      8     10 0.06666667 TRBV11-2      1
#> 3:      8     11 0.13333333 TRBV11-2      1
#> 4:      8     12 0.06666667 TRBV11-2      1
#> 5:      8     13 0.06666667 TRBV11-2      1
#> 6:      8     14 0.06666667 TRBV11-2      1
```
