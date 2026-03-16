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
