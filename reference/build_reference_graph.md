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
#> IGRAPH e0bc0c9 UNW- 785 307720 -- 
#> + attr: weight_mode (g/c), threshold (g/n), method (g/c),
#> | n_input_sequences (g/n), filter_v (g/l), build_date (g/c),
#> | immNephila_version (g/c), name (v/c), cdr3_aa (v/c), count (v/n),
#> | seq_length (v/n), samples (v/x), distance (e/n), weight (e/n)
#> + edges from e0bc0c9 (vertex names):
#>  [1] 65--66  65--67  65--68  65--69  65--70  65--71  65--72  65--73  65--74 
#> [10] 65--75  65--76  65--77  65--78  65--79  65--80  65--81  65--82  65--83 
#> [19] 65--84  65--85  65--86  65--87  65--88  65--89  65--90  65--91  65--92 
#> [28] 65--93  65--94  65--95  65--96  65--97  65--98  65--99  65--100 65--101
#> [37] 65--102 65--103 65--104 65--105 65--106 65--107 65--108 65--109 65--110
#> + ... omitted several edges
```
