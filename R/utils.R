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

#' Stop before allocating a dense matrix that will not fit
#'
#' A dense double matrix needs 8 * nrow * ncol bytes. This stops with the
#' estimate and a pointer to the scalable alternative when `n_matrices` of
#' them would exceed `getOption("immNephila.max_dense_gb", 4)`.
#'
#' @param nrow,ncol Matrix dimensions.
#' @param n_matrices How many matrices of that size the caller holds at once.
#' @param what Start of the error message, naming the object.
#' @param hint What to do instead.
#' @return `invisible(TRUE)` when the allocation is within the limit.
#' @noRd
.check_dense <- function(nrow, ncol = nrow, n_matrices = 1,
                         what = "This dense matrix", hint = NULL) {
  limit <- getOption("immNephila.max_dense_gb", 4)
  gb <- 8 * as.numeric(nrow) * as.numeric(ncol) * n_matrices / 2^30
  if (is.finite(limit) && gb > limit) {
    stop(what, " needs about ", format(signif(gb, 3), big.mark = ","),
         " GB (", format(nrow, big.mark = ","), " x ",
         format(ncol, big.mark = ","),
         if (n_matrices > 1) paste0(", ", n_matrices, " matrices"),
         "), above the limit of ", limit, " GB. ", hint,
         " Raise the limit with options(immNephila.max_dense_gb = ).",
         call. = FALSE)
  }
  invisible(TRUE)
}


#' Seed the RNG for one call and restore the caller's stream on exit
#'
#' Eight functions here take a `seed`. Seeding without restoring replaces the
#' caller's random stream, so a script that seeds once and then calls one of
#' them gets a different answer depending on whether it called it at all. That
#' is the defect this removes, and keeping the restore in one place is why it
#' is a helper rather than eight copies of the same six lines.
#'
#' Registers the restore as an `on.exit` handler in `envir`, the calling
#' function's frame, so it runs however that function returns. When
#' `.Random.seed` did not exist before the call it is removed again rather
#' than left behind, which is what makes a seeded call invisible to a session
#' that has not yet drawn a random number.
#'
#' @param seed Integer seed, or `NULL` to leave the ambient stream alone and
#'   do nothing.
#' @param envir The frame to attach the restore to. The caller's own.
#' @return `invisible(TRUE)` when the RNG was seeded, `invisible(FALSE)` when
#'   `seed` was `NULL`.
#' @noRd
.seed_locally <- function(seed, envir = parent.frame()) {
  if (is.null(seed)) return(invisible(FALSE))
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  restore <- function() {
    if (had) {
      assign(".Random.seed", old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(list = ".Random.seed", envir = .GlobalEnv)
    }
    invisible(NULL)
  }
  # The call carries the closure itself, not a name, so it resolves in any
  # frame. substitute() is what puts the function object into the call.
  do.call(base::on.exit,
          list(substitute(f(), list(f = restore)), add = TRUE),
          envir = envir)
  set.seed(as.integer(seed))
  invisible(TRUE)
}
