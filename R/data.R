#' Example TCR repertoire dataset
#'
#' A synthetic TCR beta chain repertoire dataset for demonstrating immNephila
#' functionality. Contains 5 patients (3 stable, 2 rejection) with pre- and
#' post-treatment timepoints (10 samples total). Includes realistic CDR3
#' length distributions, V gene usage, public sequences shared across samples,
#' and power-law clonotype count distributions.
#'
#' @format A data.frame with approximately 1000 rows and 6 columns:
#' \describe{
#'   \item{cdr3_aa}{CDR3 amino acid sequence (character). Follows CAS...F
#'     motif typical of TCR beta chains.}
#'   \item{v_gene}{V gene annotation, e.g., "TRBV5-1" (character).}
#'   \item{count}{Clonotype count (integer). Follows an approximate power-law
#'     distribution with few high-frequency and many low-frequency clonotypes.}
#'   \item{sample_id}{Sample identifier combining patient and timepoint,
#'     e.g., "patient_01_pre" (character).}
#'   \item{timepoint}{Treatment timepoint: "pre" or "post" (character).}
#'   \item{group}{Clinical group: "stable" or "rejection" (character).
#'     Rejection patients have higher clonal turnover between timepoints.}
#' }
#'
#' @details
#' Design properties:
#' - Stable patients share ~40% of clonotypes between pre and post timepoints
#' - Rejection patients share ~15% of clonotypes (higher turnover)
#' - ~30 public sequences are shared across multiple patients
#' - V gene usage follows realistic population frequencies
#'
#' @name nephila_example
#' @docType data
#'
#' @examples
#' data(nephila_example)
#' head(nephila_example)
#' table(nephila_example$sample_id)
NULL

#' Example paired-chain TCR repertoire dataset
#'
#' A synthetic paired-chain (alpha+beta) TCR repertoire dataset for
#' demonstrating immNephila paired-chain functionality. Contains 5 patients
#' (3 stable, 2 rejection) with pre- and post-treatment timepoints (10 samples
#' total). Each row includes both alpha and beta CDR3 sequences and V genes.
#'
#' @format A data.frame with approximately 500 rows and 8 columns:
#' \describe{
#'   \item{cdr3_aa_beta}{CDR3 beta amino acid sequence (character). Follows
#'     CAS...F motif typical of TCR beta chains.}
#'   \item{v_gene_beta}{Beta V gene annotation, e.g., "TRBV5-1" (character).}
#'   \item{cdr3_aa_alpha}{CDR3 alpha amino acid sequence (character). Follows
#'     CAV...F motif typical of TCR alpha chains.}
#'   \item{v_gene_alpha}{Alpha V gene annotation, e.g., "TRAV1-2" (character).}
#'   \item{count}{Clonotype count (integer).}
#'   \item{sample_id}{Sample identifier, e.g., "patient_01_pre" (character).}
#'   \item{timepoint}{Treatment timepoint: "pre" or "post" (character).}
#'   \item{group}{Clinical group: "stable" or "rejection" (character).}
#' }
#'
#' @details
#' Design properties:
#' - Stable patients share ~50\% of clonotypes between pre and post timepoints
#' - Rejection patients share ~20\% of clonotypes (higher turnover)
#' - ~6 public cluster templates shared across multiple patients
#' - V gene usage follows realistic population frequencies for both chains
#'
#' @name nephila_paired_example
#' @docType data
#'
#' @examples
#' data(nephila_paired_example)
#' head(nephila_paired_example)
#' table(nephila_paired_example$sample_id)
NULL
