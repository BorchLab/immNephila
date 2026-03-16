# Map a repertoire onto the reference graph

Create a probability distribution over reference graph nodes from a
patient's clonotype frequencies.

## Usage

``` r
map_repertoire_distribution(
  patient_data,
  ref_graph,
  seq_col = "cdr3_aa",
  v_col = "v_gene",
  count_col = NULL,
  membership = NULL,
  normalize = TRUE
)
```

## Arguments

- patient_data:

  data.frame for one patient/timepoint.

- ref_graph:

  Cohort reference graph from
  [`build_reference_graph()`](build_reference_graph.md).

- seq_col:

  Column name for CDR3 sequences.

- v_col:

  Column name for V genes.

- count_col:

  Optional column for counts.

- membership:

  If provided, aggregate to community level.

- normalize:

  If TRUE, normalize to sum to 1.

## Value

Named numeric vector — a probability distribution over graph nodes (or
communities).

## Examples

``` r
data(nephila_example)
rg <- build_reference_graph(nephila_example, threshold = 0.15,
                            filter_v = FALSE, verbose = FALSE)
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
dist <- map_repertoire_distribution(sub, rg)
sum(dist)  # should be ~1
#> [1] 1
```
