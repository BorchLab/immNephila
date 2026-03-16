# Example TCR repertoire dataset

A synthetic TCR beta chain repertoire dataset for demonstrating
immNephila functionality. Contains 5 patients (3 stable, 2 rejection)
with pre- and post-treatment timepoints (10 samples total). Includes
realistic CDR3 length distributions, V gene usage, public sequences
shared across samples, and power-law clonotype count distributions.

## Usage

``` r
nephila_example
```

## Format

A data.frame with approximately 1000 rows and 6 columns:

- cdr3_aa:

  CDR3 amino acid sequence (character). Follows CAS...F motif typical of
  TCR beta chains.

- v_gene:

  V gene annotation, e.g., "TRBV5-1" (character).

- count:

  Clonotype count (integer). Follows an approximate power-law
  distribution with few high-frequency and many low-frequency
  clonotypes.

- sample_id:

  Sample identifier combining patient and timepoint, e.g.,
  "patient_01_pre" (character).

- timepoint:

  Treatment timepoint: "pre" or "post" (character).

- group:

  Clinical group: "stable" or "rejection" (character). Rejection
  patients have higher clonal turnover between timepoints.

## Details

Design properties:

- Stable patients share ~40% of clonotypes between pre and post
  timepoints

- Rejection patients share ~15% of clonotypes (higher turnover)

- ~30 public sequences are shared across multiple patients

- V gene usage follows realistic population frequencies

## Examples

``` r
data(nephila_example)
head(nephila_example)
#>             cdr3_aa  v_gene count      sample_id timepoint  group
#> 1 CASAPQFKSMLLAWTQF TRBV5-1     3 patient_01_pre       pre stable
#> 2 CASAPQFCSMLLAWTQF TRBV5-1     1 patient_01_pre       pre stable
#> 3 CASAQQFKSMLLAWTQF TRBV5-1     1 patient_01_pre       pre stable
#> 4 CASRGRMFSTTVCGGGF   TRBV9    10 patient_01_pre       pre stable
#> 5 CASRGRGFSTYVCGGGF   TRBV9     1 patient_01_pre       pre stable
#> 6 CASQGRMFSTTVCAGGF   TRBV9     1 patient_01_pre       pre stable
table(nephila_example$sample_id)
#> 
#> patient_01_post  patient_01_pre patient_02_post  patient_02_pre patient_03_post 
#>              90              94              84              73              95 
#>  patient_03_pre patient_04_post  patient_04_pre patient_05_post  patient_05_pre 
#>              97              74              89              78              80 
```
