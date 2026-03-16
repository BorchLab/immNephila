# Annotate communities with epitope specificity

Match community CDR3 sequences against epitope databases (VDJdb, McPAS)
to identify likely antigen specificity.

## Usage

``` r
community_epitope(
  graph,
  membership,
  database = c("vdjdb", "mcpas", "custom"),
  reference = NULL,
  min_overlap = 2,
  p_threshold = 0.05
)
```

## Arguments

- graph:

  An igraph object with `cdr3_aa` vertex attribute.

- membership:

  Integer vector of community assignments.

- database:

  Reference database: `"vdjdb"`, `"mcpas"`, or `"custom"`.

- reference:

  For `database = "custom"`, a data.frame with columns `cdr3_aa` and
  `epitope`.

- min_overlap:

  Minimum number of matching CDR3s to consider.

- p_threshold:

  P-value threshold for enrichment.

## Value

A data.frame with one row per community.

## Examples

``` r
data(nephila_example)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, threshold = 0.15, filter_v = FALSE,
                   verbose = FALSE)
comm <- detect_communities(g, resolution = 1.0)
seqs <- igraph::vertex_attr(g, "cdr3_aa")
ref <- data.frame(
    cdr3_aa = seqs[seq_len(min(10, length(seqs)))],
    epitope = rep(c("EpA", "EpB"), length.out = min(10, length(seqs)))
)
ce <- community_epitope(g, comm$membership,
                        database = "custom", reference = ref)
head(ce)
#>   community_id size n_annotated top_epitope top_epitope_pvalue
#> 1            1    1           1        <NA>                 NA
#> 2            2    1           1        <NA>                 NA
#> 3            3    1           1        <NA>                 NA
#> 4            4    1           1        <NA>                 NA
#> 5            5    1           1        <NA>                 NA
#> 6            6    1           1        <NA>                 NA
#>   top_epitope_count annotation_fraction
#> 1                 0                   1
#> 2                 0                   1
#> 3                 0                   1
#> 4                 0                   1
#> 5                 0                   1
#> 6                 0                   1
```
