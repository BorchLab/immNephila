# Compute Leinster-Cobbold class diversity

Similarity-sensitive diversity that generalizes Hill numbers by
incorporating a similarity matrix. When `similarity = NULL` (identity),
reduces to standard Hill diversity.

## Usage

``` r
class_diversity(
  counts,
  similarity = NULL,
  q = c(0, 1, 2, Inf),
  threshold = 0.3
)
```

## Arguments

- counts:

  Named numeric vector of clonotype frequencies.

- similarity:

  Square similarity matrix (n x n). If NULL, uses identity matrix
  (standard Hill diversity). Can also be an igraph object, from which
  similarity is extracted from edge weights.

- q:

  Order(s) of diversity. q=0 (richness), q=1 (Shannon), q=2 (Simpson),
  q=Inf (Berger-Parker). Can be a vector.

- threshold:

  Decay parameter for converting distances to similarities.

## Value

Named numeric vector of diversity values, one per q value.

## Examples

``` r
counts <- c(a = 10, b = 5, c = 3, d = 1)
class_diversity(counts, q = c(0, 1, 2))
#>       q0       q1       q2 
#> 4.000000 3.112887 2.674074 
```
