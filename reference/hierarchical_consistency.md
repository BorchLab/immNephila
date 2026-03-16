# Compute hierarchical consistency between partitions

Compute hierarchical consistency between partitions

## Usage

``` r
hierarchical_consistency(
  ...,
  memberships = NULL,
  method = c("ari", "nmi", "vi")
)
```

## Arguments

- ...:

  Two or more membership vectors.

- memberships:

  Alternatively, a list of membership vectors.

- method:

  Comparison metric: `"ari"` (Adjusted Rand Index), `"nmi"` (Normalized
  Mutual Information), or `"vi"` (Variation of Information).

## Value

A single numeric (if 2 inputs) or a symmetric matrix.

## Examples

``` r
m1 <- c(1, 1, 1, 2, 2, 2)
m2 <- c(1, 1, 2, 2, 3, 3)
hierarchical_consistency(m1, m2, method = "ari")
#> [1] 0.2424242
```
