# Internal validation and utility functions

#' Validate input data for network construction
#'
#' Accepts a data.frame (already standardised) and checks that required
#' columns exist, removes NA/empty sequences, and validates amino acid
#' content.
#'
#' @param data A data.frame or data.table with standardised column names.
#' @param seq_col Column name for CDR3 sequences.
#' @param v_col Column name for V gene annotations.
#' @param id_col Optional column name for clonotype IDs.
#' @param count_col Optional column name for counts.
#' @param filter_v Logical; whether V-gene filtering is required.
#'
#' @return A cleaned data.table with validated columns.
#' @noRd
validate_input <- function(data, seq_col = "cdr3_aa", v_col = "v_gene",
                           id_col = NULL, count_col = NULL,
                           filter_v = TRUE) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame or data.table.", call. = FALSE)
  }
  if (nrow(data) == 0) {
    stop("`data` must have at least one row.", call. = FALSE)
  }

  # Support vector seq_col/v_col for paired-chain mode
  for (sc in seq_col) {
    if (!sc %in% names(data)) {
      stop("Column '", sc, "' not found in data.", call. = FALSE)
    }
  }
  if (filter_v) {
    for (vc in v_col) {
      if (!vc %in% names(data)) {
        stop("Column '", vc, "' not found in data. ",
             "Set filter_v = FALSE or provide v_col.", call. = FALSE)
      }
    }
  }
  if (!is.null(id_col) && !id_col %in% names(data)) {
    stop("Column '", id_col, "' not found in data.", call. = FALSE)
  }
  if (!is.null(count_col) && !count_col %in% names(data)) {
    stop("Column '", count_col, "' not found in data.", call. = FALSE)
  }

  dt <- as.data.table(data)

  # Check for NA/empty sequences in all seq_col columns
  na_mask <- rep(FALSE, nrow(dt))
  for (sc in seq_col) {
    na_mask <- na_mask | is.na(dt[[sc]]) | dt[[sc]] == ""
  }
  if (any(na_mask)) {
    n_na <- sum(na_mask)
    warning(n_na, " NA or empty sequences removed.", call. = FALSE)
    dt <- dt[!na_mask]
    if (nrow(dt) == 0) {
      stop("No valid sequences remaining after removing NAs.", call. = FALSE)
    }
  }

  # Validate amino acid sequences (standard 20 AAs + X wildcard)
  # For paired mode, allow semicolons in alpha chain (dual-alpha)
  valid_aa <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
  valid_aa_dual <- "^[ACDEFGHIKLMNPQRSTVWXY]+(;[ACDEFGHIKLMNPQRSTVWXY]+)?$"
  for (sc in seq_col) {
    # Use dual-alpha pattern for alpha columns, strict for others
    pattern <- if (grepl("alpha", sc, fixed = TRUE)) valid_aa_dual else valid_aa
    invalid <- !grepl(pattern, dt[[sc]])
    if (any(invalid)) {
      n_invalid <- sum(invalid)
      bad_examples <- head(dt[[sc]][invalid], 3)
      stop(n_invalid, " sequences in '", sc, "' contain invalid characters. ",
           "Expected standard amino acids (ACDEFGHIKLMNPQRSTVWXY). ",
           "Examples: ", paste(bad_examples, collapse = ", "), call. = FALSE)
    }
  }

  dt
}

#' Shannon entropy (log2)
#' @param x Numeric vector of counts or probabilities.
#' @return Scalar entropy value.
#' @noRd
shannon_entropy <- function(x) {
  x <- x[x > 0]
  if (length(x) == 0) return(0)
  p <- x / sum(x)
  -sum(p * log2(p))
}

#' Gini coefficient
#' @param x Numeric vector.
#' @return Scalar Gini coefficient.
#' @noRd
gini_coefficient <- function(x) {
  x <- sort(x)
  n <- length(x)
  if (n == 0 || sum(x) == 0) return(0)
  index <- seq_len(n)
  (2 * sum(index * x)) / (n * sum(x)) - (n + 1) / n
}

#' Null-coalescing operator
#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x
