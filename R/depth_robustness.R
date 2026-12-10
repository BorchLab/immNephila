# Depth / batch-effect robustness utilities for repertoire transport.

#' Rarefy an integer count vector to a fixed sequencing depth
#'
#' Subsample (without replacement) a vector of clonotype counts down to a
#' common total depth. This is a multivariate hypergeometric draw and is the
#' standard control for sequencing-depth batch effects: deeper repertoires
#' detect more rare and singleton clones, which inflates richness and spreads
#' optimal-transport mass over a longer tail. Rarefying every sample to the
#' same depth removes that confound before distances are computed.
#'
#' @param counts Non-negative integer vector of clonotype counts.
#' @param depth Target total depth. Must not exceed `sum(counts)` (you cannot
#'   subsample more reads than were observed).
#' @param seed Optional integer seed for reproducibility. When supplied, the
#'   RNG state is saved and restored so the global stream is left untouched.
#'   One seed covers every draw when `reps > 1`.
#' @param reps Number of independent draws. `1` (default) returns a vector,
#'   as before. Above 1 it returns a matrix with one draw per column.
#'
#' @return With `reps = 1`, an integer vector the same length as `counts`,
#'   summing to `depth`, with each element no greater than the corresponding
#'   input count. With `reps > 1`, a `length(counts)` by `reps` integer
#'   matrix whose columns each have those properties.
#'
#' @section Averaging draws:
#' The draws are returned rather than averaged on purpose. Averaging counts
#' before a distance is taken is not the same estimator as averaging the
#' distances: the averaged occupancy is denser than any single draw, which
#' shortens every transport distance, so two arms built with different
#' numbers of draws are not comparable. `rowMeans()` of this matrix is the
#' estimator [map_repertoire_distribution()] uses for `rarefy_reps`; averaging
#' the distances computed from each column separately is usually what is
#' wanted instead, and is how [depth_sensitivity()] is built.
#'
#' @seealso [depth_sensitivity()], [map_repertoire_distribution()]
#' @export
#'
#' @examples
#' rarefy_counts(c(50, 30, 20, 0, 5), depth = 40, seed = 1)
#'
#' # Twenty draws, one per column, to average distances rather than counts
#' draws <- rarefy_counts(c(50, 30, 20, 0, 5), depth = 40, reps = 20, seed = 1)
#' dim(draws)
#' unique(colSums(draws))
rarefy_counts <- function(counts, depth, seed = NULL, reps = 1L) {
  if (!is.numeric(counts)) {
    stop("`counts` must be numeric.", call. = FALSE)
  }
  if (any(counts < 0, na.rm = TRUE)) {
    stop("`counts` must be non-negative.", call. = FALSE)
  }
  if (!is.numeric(reps) || length(reps) != 1 || reps < 1) {
    stop("`reps` must be a single positive integer.", call. = FALSE)
  }
  reps <- as.integer(reps)

  counts <- as.integer(round(counts))
  total <- sum(counts)

  if (depth > total) {
    stop("Target `depth` (", depth, ") exceeds available counts (",
         total, ").", call. = FALSE)
  }
  if (depth == total) {
    return(if (reps == 1L) counts
           else matrix(counts, nrow = length(counts), ncol = reps))
  }

  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
              add = TRUE)
    } else {
      on.exit(rm(list = ".Random.seed", envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
  }

  # Multivariate hypergeometric via sequential binomial draws over the
  # remaining pool. Avoids materialising a length-`total` pool vector.
  one_draw <- function() {
    out <- integer(length(counts))
    remaining_pool <- total
    remaining_draw <- depth
    for (i in seq_along(counts)) {
      if (remaining_draw <= 0L || remaining_pool <= 0L) break
      drawn <- stats::rhyper(nn = 1, m = counts[i],
                             n = remaining_pool - counts[i],
                             k = remaining_draw)
      out[i] <- drawn
      remaining_pool <- remaining_pool - counts[i]
      remaining_draw <- remaining_draw - drawn
    }
    out
  }

  if (reps == 1L) return(one_draw())
  vapply(seq_len(reps), function(i) one_draw(), integer(length(counts)))
}


#' Diagnose sequencing-depth sensitivity of a repertoire distance
#'
#' Quantify how much of a repertoire's optimal-transport position is driven by
#' sequencing depth rather than biology. The repertoire is repeatedly rarefied
#' to a ladder of depths, and at each depth the OT distance between the
#' subsampled distribution and the full-depth distribution is recorded. Because
#' both come from the \emph{same} sample, any non-zero distance is a pure depth
#' artefact. A flat curve near zero means the distance is depth-robust; a steep
#' curve means depth is a confounder and rarefaction (see
#' [map_repertoire_distribution()] `rarefy_to`) is warranted.
#'
#' @param patient_data Repertoire data for one sample (same formats as
#'   [map_repertoire_distribution()]).
#' @param ref_graph Cohort reference graph from [build_reference_graph()].
#' @param cost_matrix Transport cost matrix from [compute_graph_distances()]
#'   (must match the resolution implied by `membership`).
#' @param depths Integer vector of target depths. If `NULL`, an eight-point
#'   ladder spanning 10–90% of the full matched depth is generated.
#' @param reps Number of rarefaction draws per depth (default 5).
#' @param max_iter,tol Passed to [repertoire_wasserstein()].
#' @param method,epsilon,debias Passed to [repertoire_wasserstein()]. Debiased
#'   Sinkhorn divergence is used by default so the curve reflects geometry, not
#'   entropic bias.
#' @param chains,seq_col,v_col,count_col Column / chain selectors passed to
#'   [map_repertoire_distribution()].
#' @param membership Optional community assignment for coarse-resolution
#'   distances.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A `data.frame` with columns `depth`, `rep`, and `distance`
#'   (long format, ready for ggplot). The slope of `distance` regressed on
#'   `depth` is attached as `attr(out, "slope")` and the full matched depth as
#'   `attr(out, "full_depth")`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' ds <- depth_sensitivity(sub, rg, cm, reps = 3, count_col = "count",
#'                         epsilon = 0.1, seed = 1)
#' attr(ds, "slope")
depth_sensitivity <- function(patient_data,
                              ref_graph,
                              cost_matrix,
                              depths = NULL,
                              reps = 5,
                              method = c("sinkhorn", "exact"),
                              epsilon = NULL,
                              debias = TRUE,
                              max_iter = 5000,
                              tol = 1e-6,
                              chains = "TRB",
                              seq_col = "cdr3_aa",
                              v_col = "v_gene",
                              count_col = NULL,
                              membership = NULL,
                              seed = NULL) {
  method <- match.arg(method)

  map_args <- list(patient_data = patient_data, ref_graph = ref_graph,
                   chains = chains, seq_col = seq_col, v_col = v_col,
                   count_col = count_col, membership = membership)

  # Full-depth reference distribution and the total matched depth.
  d_full <- do.call(map_repertoire_distribution, map_args)
  counts_full <- do.call(map_repertoire_distribution,
                         c(map_args, list(normalize = FALSE)))
  full_depth <- round(sum(counts_full))

  if (is.null(depths)) {
    depths <- unique(round(seq(0.1, 0.9, length.out = 8) * full_depth))
    depths <- depths[depths >= 1 & depths < full_depth]
  } else {
    depths <- depths[depths >= 1 & depths <= full_depth]
  }
  if (length(depths) == 0) {
    stop("No valid depths below the full matched depth (", full_depth, ").",
         call. = FALSE)
  }

  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
              add = TRUE)
    } else {
      on.exit(rm(list = ".Random.seed", envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
  }

  # Build the kernel once: every rarefied solve reuses it
  if (method == "sinkhorn") {
    cost_matrix <- .as_ot_kernel(cost_matrix, epsilon)
    epsilon <- cost_matrix$epsilon
  }

  grid <- expand.grid(rep = seq_len(reps), depth = depths,
                      KEEP.OUT.ATTRS = FALSE)
  grid$distance <- vapply(seq_len(nrow(grid)), function(k) {
    d_sub <- do.call(map_repertoire_distribution,
                     c(map_args, list(rarefy_to = grid$depth[k],
                                      rarefy_reps = 1, seed = NULL)))
    repertoire_wasserstein(d_sub, d_full, cost_matrix, method = method,
                           epsilon = epsilon, debias = debias,
                           max_iter = max_iter, tol = tol)$distance
  }, numeric(1))

  out <- grid[, c("depth", "rep", "distance")]
  rownames(out) <- NULL

  slope <- tryCatch(
    unname(stats::coef(stats::lm(distance ~ depth, data = out))[["depth"]]),
    error = function(e) NA_real_
  )
  attr(out, "slope") <- slope
  attr(out, "full_depth") <- full_depth
  out
}
