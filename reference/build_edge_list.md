# Build an edge list from sequences

Lower-level function that computes pairwise distances and returns an
edge list without constructing the igraph object.

## Usage

``` r
build_edge_list(
  sequences,
  v_genes = NULL,
  filter_v = TRUE,
  threshold = 0.1,
  method = c("normalized_levenshtein", "levenshtein", "hamming"),
  weight_mode = c("binary", "weighted"),
  self_loops = FALSE,
  return_distances = TRUE
)
```

## Arguments

- sequences:

  Character vector of CDR3 amino acid sequences.

- v_genes:

  Character vector of V gene annotations (same length as sequences).
  NULL if not using V-gene filtering.

- filter_v:

  Logical. If TRUE and v_genes provided, only compute distances within
  V-gene groups.

- threshold:

  Distance threshold for edge inclusion.

- method:

  Distance metric: `"normalized_levenshtein"`, `"levenshtein"`, or
  `"hamming"`.

- weight_mode:

  Edge weighting: `"binary"` or `"weighted"`.

- self_loops:

  Logical. Include self-loops? Default FALSE.

- return_distances:

  Logical. Include raw distance column? Default TRUE.

## Value

A data.table with columns: `from`, `to`, `distance` (if
`return_distances`), `weight`, and `v_gene` (if `filter_v`).

## Examples

``` r
seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY")
build_edge_list(seqs, threshold = 0.3, method = "normalized_levenshtein")
#>      from     to  distance weight
#>    <char> <char>     <num>  <num>
#> 1:      1      2 0.1428571      1
#> 2:      1      3 0.1428571      1
#> 3:      2      3 0.2857143      1
```
