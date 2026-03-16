# Build a TCR sequence-similarity network

Constructs a TCR/BCR sequence-similarity network as an igraph object.
Edges connect sequences whose pairwise distance is within a specified
threshold, with optional V-gene partitioning for computational
efficiency.

## Usage

``` r
build_network(
  data,
  seq_col = "cdr3_aa",
  v_col = "v_gene",
  id_col = NULL,
  count_col = NULL,
  filter_v = TRUE,
  weight_mode = c("binary", "weighted"),
  threshold = 0.1,
  method = c("normalized_levenshtein", "levenshtein", "hamming"),
  self_loops = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  A data.frame or data.table containing TCR/BCR repertoire data.

- seq_col:

  Column name for CDR3 amino acid sequences (character).

- v_col:

  Column name for V gene annotations (character).

- id_col:

  Optional column name for unique clonotype identifiers. If NULL,
  auto-generated from row indices.

- count_col:

  Optional column name for clonotype counts/frequencies. Stored as
  vertex attribute.

- filter_v:

  Logical. If TRUE, only compute edges between sequences sharing the
  same V gene. Default TRUE.

- weight_mode:

  Edge weighting strategy: `"binary"` (unweighted, presence/absence) or
  `"weighted"` (continuous weights = 1 - normalized distance).

- threshold:

  Distance threshold for edge inclusion. For normalized metrics, on \[0,
  1\] scale (default 0.1). Sequences with distance \<= threshold are
  connected.

- method:

  Distance metric: `"normalized_levenshtein"` (default),
  `"levenshtein"`, or `"hamming"`.

- self_loops:

  Logical. Include self-loops? Default FALSE.

- verbose:

  Logical. Print progress messages? Default TRUE.

## Value

An `igraph` object with vertex attributes (`name`, `cdr3_aa`, `v_gene`,
`count`, `seq_length`), edge attributes (`distance`, `weight`,
`method`), and graph attributes (`weight_mode`, `threshold`, `method`,
`n_input_sequences`, `filter_v`, `build_date`, `immNephila_version`).

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, weight_mode = "binary", threshold = 0.15)
#> Building network: 94 unique sequences (94 input rows)
#> Network: 94 nodes, 523 edges
g
#> IGRAPH c160a47 UNW- 94 523 -- 
#> + attr: weight_mode (g/c), threshold (g/n), method (g/c),
#> | n_input_sequences (g/n), filter_v (g/l), build_date (g/c),
#> | immNephila_version (g/c), name (v/c), cdr3_aa (v/c), count (v/n),
#> | seq_length (v/n), v_gene (v/c), distance (e/n), v_gene (e/c), weight
#> | (e/n)
#> + edges from c160a47 (vertex names):
#>  [1] 8 --9  8 --10 8 --11 8 --12 8 --13 8 --14 8 --15 8 --32 8 --33 8 --34
#> [11] 8 --59 8 --60 8 --68 8 --69 8 --70 8 --71 8 --72 8 --73 8 --74 9 --10
#> [21] 9 --11 9 --12 9 --13 9 --14 9 --15 9 --32 9 --33 9 --34 9 --59 9 --60
#> [31] 9 --68 9 --69 9 --70 9 --71 9 --72 9 --73 9 --74 10--11 10--12 10--13
#> + ... omitted several edges
```
