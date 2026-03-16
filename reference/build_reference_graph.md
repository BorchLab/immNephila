# Build a cohort-level reference graph

Construct a reference graph from the union of all unique clonotypes
across patients and timepoints.

## Usage

``` r
build_reference_graph(
  cohort_data,
  seq_col = "cdr3_aa",
  v_col = "v_gene",
  sample_col = "sample_id",
  count_col = NULL,
  method = c("normalized_levenshtein", "levenshtein", "hamming"),
  threshold = 0.1,
  weight_mode = c("binary", "weighted"),
  filter_v = TRUE,
  verbose = TRUE
)
```

## Arguments

- cohort_data:

  A data.frame containing ALL repertoire data across
  patients/timepoints.

- seq_col:

  Column name for CDR3 sequences.

- v_col:

  Column name for V gene annotations.

- sample_col:

  Column identifying which sample each sequence belongs to.

- count_col:

  Optional column for clonotype counts.

- method:

  Distance metric (passed to [`build_network()`](build_network.md)).

- threshold:

  Distance threshold (passed to [`build_network()`](build_network.md)).

- weight_mode:

  Edge weighting (passed to [`build_network()`](build_network.md)).

- filter_v:

  Logical. V-gene filtering (passed to
  [`build_network()`](build_network.md)).

- verbose:

  Print progress?

## Value

An igraph object representing the cohort-level reference graph with a
`samples` vertex attribute listing which samples contain each clonotype.

## Examples

``` r
data(nephila_example)
rg <- build_reference_graph(nephila_example, threshold = 0.15,
                            filter_v = FALSE, verbose = FALSE)
rg
#> IGRAPH 2d4bfa7 UNW- 785 902 -- 
#> + attr: weight_mode (g/c), threshold (g/n), method (g/c),
#> | n_input_sequences (g/n), filter_v (g/l), build_date (g/c),
#> | immNephila_version (g/c), name (v/c), cdr3_aa (v/c), count (v/n),
#> | seq_length (v/n), samples (v/x), distance (e/n), weight (e/n)
#> + edges from 2d4bfa7 (vertex names):
#>  [1] 1 --2   1 --3   2 --3   4 --5   4 --6   4 --7   4 --105 4 --106 4 --107
#> [10] 4 --108 4 --109 5 --7   5 --107 7 --105 7 --107 8 --9   8 --10  8 --11 
#> [19] 8 --12  8 --13  8 --14  8 --15  9 --15  10--12  10--13  10--14  10--15 
#> [28] 11--13  12--13  12--14  12--15  13--14  13--15  14--15  16--17  16--18 
#> [37] 16--19  16--20  16--21  16--22  16--112 16--113 19--113 21--22  21--112
#> + ... omitted several edges
```
