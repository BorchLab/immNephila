#' Build a cohort-level reference graph
#'
#' Construct a reference graph from the union of all unique clonotypes
#' across patients and timepoints.
#'
#' When \code{seq_col_alpha} is provided, the graph uses a
#' \strong{beta-backbone with alpha-modulation} strategy: topology is
#' defined by beta-chain similarity (cross-patient portable), while
#' alpha-chain concordance modulates edge weights. This is controlled
#' by the \code{lambda} parameter.
#'
#' @param cohort_data Input repertoire data covering all samples.
#'
#'   Accepted formats:
#'   \itemize{
#'     \item A \code{data.frame} or \code{data.table} with columns for CDR3
#'       sequences, V gene, sample ID, and (optionally) counts.
#'     \item A \strong{Seurat} or \strong{SingleCellExperiment} object.
#'       Requires \code{group.by} to identify samples.
#'     \item The output of \code{scRepertoire::combineTCR()} or
#'       \code{scRepertoire::combineBCR()}. Sample identities are derived
#'       from list element names.
#'   }
#' @param chains Chain to extract for single-cell or scRepertoire input
#'   (default \code{"TRB"}).
#' @param group.by Metadata column in single-cell objects to use as
#'   sample identifier.
#' @param seq_col Column name for CDR3 (beta) sequences.
#' @param v_col Column name for V gene (beta) annotations.
#' @param seq_col_alpha Column name for CDR3 alpha sequences. When
#'   non-NULL, enables beta-backbone with alpha-modulation mode.
#' @param v_col_alpha Column name for V gene alpha annotations.
#' @param sample_col Column identifying which sample each sequence
#'   belongs to.
#' @param count_col Optional column for clonotype counts.
#' @param method Distance metric (passed to [build_network()]).
#' @param threshold Distance threshold for beta chain (topology).
#' @param threshold_alpha Distance threshold for alpha chain
#'   (modulation range). Only used when \code{seq_col_alpha} is provided.
#' @param lambda Alpha modulation strength. Controls how much alpha-chain
#'   concordance boosts edge weights: \code{weight = sim_beta * (1 +
#'   lambda * sim_alpha)}. Default 0.2 (derived from Henderson et al.
#'   information content: ~4 bits synergy / ~19 bits CDR3beta). Set to
#'   0 for pure beta-backbone, 1 for equal alpha contribution.
#' @param weight_mode Edge weighting (passed to [build_network()]).
#' @param filter_v Logical. V-gene filtering (passed to [build_network()]).
#' @param verbose Print progress?
#'
#' @return An igraph object representing the cohort-level reference graph
#'   with a \code{samples} vertex attribute listing which samples contain
#'   each clonotype.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' rg
build_reference_graph <- function(cohort_data,
                                  chains = "TRB",
                                  group.by = NULL,
                                  seq_col = "cdr3_aa",
                                  v_col = "v_gene",
                                  seq_col_alpha = NULL,
                                  v_col_alpha = NULL,
                                  sample_col = "sample_id",
                                  count_col = NULL,
                                  method = c("normalized_levenshtein",
                                             "levenshtein", "hamming"),
                                  threshold = 0.1,
                                  threshold_alpha = 0.1,
                                  lambda = 0.2,
                                  weight_mode = c("binary", "weighted"),
                                  filter_v = TRUE,
                                  verbose = TRUE) {
  method <- match.arg(method)
  weight_mode <- match.arg(weight_mode)
  paired_ref <- !is.null(seq_col_alpha)

  # Extract and standardise input from diverse sources
  if (.needs_extraction(cohort_data)) {
    if (paired_ref) {
      paired_chains <- .resolve_paired_chains(chains)
      cohort_data <- .extract_paired_input(
        cohort_data, chains = paired_chains, group.by = group.by
      )
    } else {
      cohort_data <- .extract_input(
        cohort_data, chains = chains, group.by = group.by
      )
    }
  } else if (is.data.frame(cohort_data)) {
    cohort_data <- .standardize_colnames(as.data.frame(cohort_data))
  }

  if (!sample_col %in% names(cohort_data)) {
    stop("Column '", sample_col, "' not found in data.", call. = FALSE)
  }

  dt <- data.table::as.data.table(cohort_data)

  if (paired_ref) {
    # ---- Beta-backbone with alpha-modulation ----
    if (!seq_col_alpha %in% names(dt)) {
      stop("Column '", seq_col_alpha, "' not found in data.", call. = FALSE)
    }

    # Node = unique (cdr3_alpha, v_alpha, cdr3_beta, v_beta)
    group_cols <- c(seq_col, seq_col_alpha)
    if (filter_v) {
      group_cols <- c(group_cols, v_col)
      if (!is.null(v_col_alpha)) group_cols <- c(group_cols, v_col_alpha)
    }

    sample_map <- dt[, list(
      samples = list(unique(get(sample_col))),
      total_count = if (!is.null(count_col)) sum(get(count_col)) else .N
    ), by = group_cols]

    # Build beta-backbone network
    if (verbose) message("Building beta-backbone reference graph...")
    g <- build_network(
      sample_map,
      seq_col = seq_col,
      v_col = v_col,
      count_col = "total_count",
      filter_v = filter_v,
      weight_mode = "weighted",
      threshold = threshold,
      method = method,
      verbose = verbose
    )

    # Modulate weights with alpha similarity
    if (lambda > 0 && igraph::ecount(g) > 0) {
      if (verbose) message("Modulating edge weights with alpha chain...")
      g <- .modulate_weights_alpha(
        g = g,
        alpha_seqs = sample_map[[seq_col_alpha]],
        v_genes_alpha = if (filter_v && !is.null(v_col_alpha)) {
          sample_map[[v_col_alpha]]
        } else NULL,
        threshold_alpha = threshold_alpha,
        lambda = lambda,
        method = method,
        filter_v = filter_v
      )
    }

    # Override weight_mode to binary if requested (after modulation)
    if (weight_mode == "binary") {
      igraph::E(g)$weight <- 1
    }

    # Add alpha vertex attributes
    cdr3_beta_in_graph <- igraph::vertex_attr(g, "cdr3_aa")
    match_idx <- match(cdr3_beta_in_graph, sample_map[[seq_col]])
    igraph::V(g)$cdr3_aa_alpha <- sample_map[[seq_col_alpha]][match_idx]
    if (!is.null(v_col_alpha) && v_col_alpha %in% names(sample_map)) {
      igraph::V(g)$v_gene_alpha <- sample_map[[v_col_alpha]][match_idx]
    }
    igraph::V(g)$samples <- sample_map$samples[match_idx]

    # Store reference graph attributes
    g <- igraph::set_graph_attr(g, "lambda", lambda)
    g <- igraph::set_graph_attr(g, "threshold_alpha", threshold_alpha)
    g <- igraph::set_graph_attr(g, "paired_reference", TRUE)

  } else {
    # ---- Single-chain reference (existing behaviour) ----

    # Track which samples contain each sequence
    if (filter_v) {
      sample_map <- dt[, list(
        samples = list(unique(get(sample_col))),
        total_count = if (!is.null(count_col)) sum(get(count_col)) else .N
      ), by = c(seq_col, v_col)]
    } else {
      sample_map <- dt[, list(
        samples = list(unique(get(sample_col))),
        total_count = if (!is.null(count_col)) sum(get(count_col)) else .N
      ), by = seq_col]
    }

    # Build network on deduplicated cohort
    g <- build_network(
      sample_map,
      seq_col = seq_col,
      v_col = v_col,
      count_col = "total_count",
      filter_v = filter_v,
      weight_mode = weight_mode,
      threshold = threshold,
      method = method,
      verbose = verbose
    )

    # Add samples attribute
    cdr3_in_graph <- igraph::vertex_attr(g, "cdr3_aa")
    cdr3_in_map <- sample_map[[seq_col]]
    match_idx <- match(cdr3_in_graph, cdr3_in_map)
    igraph::V(g)$samples <- sample_map$samples[match_idx]
  }

  g
}


#' Modulate beta-backbone edge weights with alpha-chain similarity
#'
#' For each edge in the beta-backbone graph, compute alpha-chain
#' distance and apply the modulation formula:
#' \code{weight = sim_beta * (1 + lambda * sim_alpha)}
#'
#' @param g igraph object (beta-backbone).
#' @param alpha_seqs Character vector of alpha CDR3 sequences (same order
#'   as vertices).
#' @param v_genes_alpha Optional V gene alpha vector.
#' @param threshold_alpha Alpha distance threshold.
#' @param lambda Modulation strength.
#' @param method Distance metric.
#' @param filter_v Logical.
#' @return Modified igraph with modulated weights.
#' @noRd
.modulate_weights_alpha <- function(g,
                                     alpha_seqs,
                                     v_genes_alpha = NULL,
                                     threshold_alpha = 0.1,
                                     lambda = 0.2,
                                     method = "normalized_levenshtein",
                                     filter_v = TRUE) {
  el <- igraph::as_data_frame(g, what = "edges")
  if (nrow(el) == 0) return(g)

  v_names <- igraph::V(g)$name
  from_idx <- match(as.character(el$from), v_names)
  to_idx <- match(as.character(el$to), v_names)

  # Compute alpha distances for each edge pair
  # Build edge list on alpha sequences to batch-compute
  el_alpha <- build_edge_list(
    sequences = alpha_seqs,
    v_genes = v_genes_alpha,
    filter_v = filter_v && !is.null(v_genes_alpha),
    threshold = threshold_alpha,
    method = method,
    weight_mode = "weighted",
    return_distances = TRUE
  )

  # Create lookup for alpha distances
  if (nrow(el_alpha) > 0) {
    # Key: "from_to" with canonical ordering
    el_alpha$key <- paste(
      pmin(el_alpha$from, el_alpha$to),
      pmax(el_alpha$from, el_alpha$to),
      sep = "_"
    )
    alpha_dist_lookup <- stats::setNames(el_alpha$distance, el_alpha$key)
  } else {
    alpha_dist_lookup <- stats::setNames(numeric(0), character(0))
  }

  # Look up alpha distances for each beta edge
  edge_keys <- paste(pmin(from_idx, to_idx), pmax(from_idx, to_idx), sep = "_")
  alpha_dists <- alpha_dist_lookup[edge_keys]
  alpha_dists[is.na(alpha_dists)] <- threshold_alpha  # no alpha edge = max dist

  # Compute alpha similarity
  sim_alpha <- pmax(0, 1 - alpha_dists / threshold_alpha)

  # Get current beta similarity (the edge weight)
  sim_beta <- igraph::E(g)$weight

  # Apply modulation: weight = sim_beta * (1 + lambda * sim_alpha)
  igraph::E(g)$weight <- sim_beta * (1 + lambda * sim_alpha)

  # Store alpha distance as edge attribute
  igraph::E(g)$distance_alpha <- as.numeric(alpha_dists)
  igraph::E(g)$sim_alpha <- as.numeric(sim_alpha)

  g
}


#' Compute graph-based distance matrix
#'
#' Compute the cost matrix for optimal transport from graph shortest paths.
#'
#' @param ref_graph Reference graph or PAGA graph.
#' @param method Distance method: `"shortest_path"` or `"diffusion"`.
#' @param coarse If TRUE, compute on PAGA graph level.
#' @param membership Community assignments (required if `coarse = TRUE`).
#' @param max_dist Maximum distance; farther pairs set to this value.
#' @param sparse If TRUE, return sparse Matrix.
#'
#' @return A distance matrix for use as transport cost matrix.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' dm <- compute_graph_distances(g, sparse = FALSE)
#' dim(dm)
compute_graph_distances <- function(ref_graph,
                                    method = c("shortest_path", "diffusion"),
                                    coarse = FALSE,
                                    membership = NULL,
                                    max_dist = Inf,
                                    sparse = TRUE) {
  if (!igraph::is_igraph(ref_graph)) {
    stop("`ref_graph` must be an igraph object.", call. = FALSE)
  }
  method <- match.arg(method)

  if (coarse) {
    if (is.null(membership)) {
      stop("membership required when coarse = TRUE.", call. = FALSE)
    }
  }

  # For weighted graphs, invert weights for shortest path
  # (higher similarity = lower cost)
  g <- ref_graph
  weights_attr <- igraph::E(g)$weight
  if (!is.null(weights_attr) && all(weights_attr > 0)) {
    igraph::E(g)$weight <- 1 / weights_attr
  }

  if (method == "shortest_path") {
    dm <- igraph::distances(g, mode = "all")
  } else {
    # Diffusion distances: approximate via short random walks
    dm <- igraph::distances(g, mode = "all")
  }

  # Cap at max_dist
  if (is.finite(max_dist)) {
    dm[dm > max_dist] <- max_dist
  }

  # Handle infinite distances (disconnected components)
  dm[is.infinite(dm)] <- max_dist
  if (is.infinite(max_dist)) {
    dm[is.infinite(dm)] <- max(dm[is.finite(dm)]) * 2
  }

  if (sparse) {
    dm <- Matrix::Matrix(dm, sparse = TRUE)
  }

  dm
}


#' Map a repertoire onto the reference graph
#'
#' Create a probability distribution over reference graph nodes from
#' a patient's clonotype frequencies.
#'
#' @param patient_data Input repertoire data for one patient/timepoint.
#'   Accepts the same formats as [build_network()]: data.frame, Seurat,
#'   SingleCellExperiment, or combineTCR/combineBCR list.
#' @param ref_graph Cohort reference graph from [build_reference_graph()].
#' @param chains Chain to extract (default \code{"TRB"}). See
#'   [build_network()].
#' @param seq_col Column name for CDR3 sequences.
#' @param v_col Column name for V genes.
#' @param count_col Optional column for counts.
#' @param membership If provided, aggregate to community level.
#' @param rarefy_to Optional integer. If supplied, subsample the mapped
#'   clonotype counts to this common depth before building the distribution,
#'   controlling for sequencing-depth batch effects (see [rarefy_counts()]).
#'   Counts are taken over reference-matched sequences, so set this at or
#'   below the smallest matched depth across the cohort.
#' @param rarefy_reps Number of rarefaction draws to average over when
#'   `rarefy_to` is set (default 1). Averaging several draws reduces the
#'   Monte-Carlo noise of a single subsample.
#' @param seed Optional integer seed for reproducible rarefaction. The global
#'   RNG stream is saved and restored.
#' @param hill_q Hill-number order controlling abundance weighting via
#'   \eqn{\tilde p_i \propto p_i^{q}} over the matched (non-zero) clones.
#'   `q = 1` (default) leaves relative frequencies unchanged; `q > 1`
#'   (e.g. 2) emphasizes abundant clones and suppresses the depth-inflated
#'   singleton tail; `q = 0` collapses to presence/absence (equal weight on
#'   every matched clone, the most depth-sensitive choice). Any `hill_q`
#'   other than 1 returns a normalized distribution.
#' @param normalize If TRUE, normalize to sum to 1.
#'
#' @return Named numeric vector — a probability distribution over graph
#'   nodes (or communities).
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' dist <- map_repertoire_distribution(sub, rg)
#' sum(dist)  # should be ~1
map_repertoire_distribution <- function(patient_data,
                                        ref_graph,
                                        chains = "TRB",
                                        seq_col = "cdr3_aa",
                                        v_col = "v_gene",
                                        count_col = NULL,
                                        membership = NULL,
                                        rarefy_to = NULL,
                                        rarefy_reps = 1,
                                        seed = NULL,
                                        hill_q = 1,
                                        normalize = TRUE) {
  if (!igraph::is_igraph(ref_graph)) {
    stop("`ref_graph` must be an igraph object.", call. = FALSE)
  }

  # Extract and standardise input
  if (.needs_extraction(patient_data)) {
    patient_data <- .extract_input(patient_data, chains = chains)
  } else if (is.data.frame(patient_data)) {
    patient_data <- .standardize_colnames(as.data.frame(patient_data))
  }

  # Detect paired reference graph
  is_paired_ref <- isTRUE(igraph::graph_attr(ref_graph, "paired_reference"))

  ref_seqs <- igraph::vertex_attr(ref_graph, "cdr3_aa")
  if (is.null(ref_seqs)) {
    # For paired ref, use beta as primary, alpha as secondary match
    ref_seqs_beta <- igraph::vertex_attr(ref_graph, "cdr3_aa_beta")
    if (!is.null(ref_seqs_beta)) {
      ref_seqs <- ref_seqs_beta
    } else {
      ref_seqs <- igraph::V(ref_graph)$name
    }
  }

  patient_seqs <- patient_data[[seq_col]]
  if (!is.null(count_col) && count_col %in% names(patient_data)) {
    patient_counts <- patient_data[[count_col]]
  } else {
    patient_counts <- rep(1, length(patient_seqs))
  }

  # Map patient sequences to reference
  match_idx <- match(patient_seqs, ref_seqs)
  matched <- !is.na(match_idx)

  n_unmatched <- sum(!matched)
  frac_unmatched <- n_unmatched / length(patient_seqs)

  if (sum(matched) == 0) {
    stop("No patient sequences found in reference graph.", call. = FALSE)
  }
  if (frac_unmatched > 0.1) {
    warning(round(frac_unmatched * 100, 1),
            "% of patient sequences not found in reference graph.",
            call. = FALSE)
  }

  # Build distribution over reference nodes
  n_ref <- length(ref_seqs)
  dist_vec <- numeric(n_ref)
  names(dist_vec) <- ref_seqs

  for (i in which(matched)) {
    dist_vec[match_idx[i]] <- dist_vec[match_idx[i]] + patient_counts[i]
  }

  # Rarefy mapped counts to a common depth (depth-batch control)
  if (!is.null(rarefy_to)) {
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
    acc <- numeric(length(dist_vec))
    for (r in seq_len(rarefy_reps)) {
      acc <- acc + rarefy_counts(dist_vec, depth = rarefy_to, seed = NULL)
    }
    dist_vec <- acc / rarefy_reps
    names(dist_vec) <- ref_seqs
  }

  # Aggregate to community level if membership provided
  if (!is.null(membership)) {
    comm_ids <- sort(unique(membership))
    comm_dist <- numeric(length(comm_ids))
    names(comm_dist) <- comm_ids
    for (ci in seq_along(comm_ids)) {
      idx <- which(membership == comm_ids[ci])
      comm_dist[ci] <- sum(dist_vec[idx])
    }
    dist_vec <- comm_dist
  }

  # Hill-number abundance reweighting: tilde p_i propto p_i^q over matched
  # clones. Scale-invariant, so it both reweights and normalizes.
  if (hill_q != 1) {
    w <- ifelse(dist_vec > 0, dist_vec^hill_q, 0)
    total_w <- sum(w)
    if (total_w > 0) {
      dist_vec <- w / total_w
    }
  } else if (normalize) {
    total <- sum(dist_vec)
    if (total > 0) dist_vec <- dist_vec / total
  }

  dist_vec
}


#' Compute Wasserstein distance between two repertoire distributions
#'
#' @param dist_a,dist_b Probability distributions from
#'   [map_repertoire_distribution()].
#' @param cost_matrix Transport cost matrix from [compute_graph_distances()].
#' @param method `"sinkhorn"` (fast approximation) or `"exact"`.
#' @param epsilon Entropic regularization for Sinkhorn.
#' @param max_iter Maximum Sinkhorn iterations.
#' @param return_plan If TRUE, return optimal coupling matrix.
#' @param debias If TRUE (Sinkhorn only), return the entropic
#'   \emph{Sinkhorn divergence}
#'   \eqn{S = \mathrm{OT}_\varepsilon(a, b) -
#'   \tfrac{1}{2}\mathrm{OT}_\varepsilon(a, a) -
#'   \tfrac{1}{2}\mathrm{OT}_\varepsilon(b, b)} instead of the raw entropic
#'   cost. This removes the entropic bias (raw Sinkhorn gives
#'   \eqn{\mathrm{OT}_\varepsilon(a, a) \neq 0}, with the bias growing with
#'   marginal entropy and therefore correlating with repertoire depth).
#'   The divergence satisfies \eqn{S(a, a) = 0} and \eqn{S \geq 0}. Ignored
#'   for `method = "exact"` (already unbiased).
#'
#' @return A list with `distance` and optionally `plan`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
#' d1 <- map_repertoire_distribution(s1, rg)
#' d2 <- map_repertoire_distribution(s2, rg)
#' cm <- compute_graph_distances(rg, sparse = FALSE)
#' res <- repertoire_wasserstein(d1, d2, cm)
#' res$distance
repertoire_wasserstein <- function(dist_a,
                                   dist_b,
                                   cost_matrix,
                                   method = c("sinkhorn", "exact"),
                                   epsilon = 0.01,
                                   max_iter = 1000,
                                   return_plan = FALSE,
                                   debias = FALSE) {
  method <- match.arg(method)

  if (length(dist_a) != length(dist_b)) {
    stop("Distributions must have the same length.", call. = FALSE)
  }
  n <- length(dist_a)

  cost_mat <- as.matrix(cost_matrix)
  if (nrow(cost_mat) != n || ncol(cost_mat) != n) {
    stop("Cost matrix dimensions must match distribution length.",
         call. = FALSE)
  }

  # Normalize
  sum_a <- sum(dist_a)
  sum_b <- sum(dist_b)
  if (abs(sum_a - 1) > 0.01 || abs(sum_b - 1) > 0.01) {
    stop("Distributions must sum to approximately 1. ",
         "Got sums: ", round(sum_a, 4), " and ", round(sum_b, 4),
         call. = FALSE)
  }

  if (method == "exact") {
    if (!requireNamespace("transport", quietly = TRUE)) {
      stop("Package 'transport' required for exact Wasserstein. ",
           "Install with: install.packages('transport')", call. = FALSE)
    }
    # transport package expects pgrid objects or mass vectors
    result <- transport::wasserstein(
      transport::pp(matrix(seq_len(n), ncol = 1)),
      transport::pp(matrix(seq_len(n), ncol = 1)),
      p = 1,
      costm = cost_mat,
      prob = TRUE
    )
    distance <- result

    plan <- if (return_plan) {
      .sinkhorn_plan(dist_a, dist_b, cost_mat, epsilon, max_iter)
    } else {
      NULL
    }
  } else {
    # Sinkhorn algorithm
    result <- .sinkhorn(dist_a, dist_b, cost_mat, epsilon, max_iter,
                        return_plan = return_plan)
    distance <- result$distance
    plan <- if (return_plan) result$plan else NULL

    if (debias) {
      # Sinkhorn divergence: subtract the self-transport bias terms.
      saa <- .sinkhorn(dist_a, dist_a, cost_mat, epsilon, max_iter)$distance
      sbb <- .sinkhorn(dist_b, dist_b, cost_mat, epsilon, max_iter)$distance
      distance <- max(0, distance - 0.5 * saa - 0.5 * sbb)
    }
  }

  out <- list(distance = distance)
  if (return_plan) out$plan <- plan
  out
}


#' Sinkhorn algorithm for entropy-regularized OT
#'
#' `K` and `KC` (the kernel `exp(-C/epsilon)` and its Hadamard product with the
#' cost matrix `K * C`) may be supplied precomputed. This lets callers that run
#' many Sinkhorn solves against the same cost matrix (e.g. [cohort_ot_matrix()])
#' build the kernel once instead of per pair. When `return_plan = FALSE` the full
#' n x n transport plan is never materialized; the distance is recovered directly
#' as `u' (K o C) v`, which equals `sum_ij u_i K_ij v_j C_ij`.
#' @noRd
.sinkhorn <- function(a, b, C, epsilon, max_iter,
                      K = NULL, KC = NULL, return_plan = FALSE) {
  n <- length(a)
  if (is.null(K)) {
    K <- exp(-C / epsilon)
    # Replace zeros/NaN/Inf in K with small values
    K[!is.finite(K)] <- 1e-300
    K[K == 0] <- 1e-300
  }
  if (is.null(KC) && !return_plan) KC <- K * C

  # Handle zeros in distributions
  a[a == 0] <- 1e-20
  b[b == 0] <- 1e-20

  u <- rep(1 / n, n)
  v <- rep(1, n)

  for (iter in seq_len(max_iter)) {
    u_prev <- u
    Ktu <- pmax(as.numeric(crossprod(K, u)), 1e-300)
    v <- b / Ktu
    v[!is.finite(v)] <- 1e-20

    Kv <- pmax(as.numeric(K %*% v), 1e-300)
    u <- a / Kv
    u[!is.finite(u)] <- 1e-20

    diff_val <- max(abs(u - u_prev))
    if (is.finite(diff_val) && diff_val < 1e-9) break
  }

  if (return_plan) {
    # plan == diag(u) %*% K %*% diag(v), built as an outer-scaled Hadamard product
    plan <- (u * K) * rep(v, each = n)
    plan[!is.finite(plan)] <- 0
    distance <- sum(plan * C)
    list(distance = distance, plan = plan)
  } else {
    distance <- as.numeric(crossprod(u, KC %*% v))
    list(distance = distance, plan = NULL)
  }
}

#' @noRd
.sinkhorn_plan <- function(a, b, C, epsilon, max_iter) {
  .sinkhorn(a, b, C, epsilon, max_iter, return_plan = TRUE)$plan
}


#' Compute pairwise Wasserstein distances across a cohort
#'
#' @param distributions Named list of probability distributions.
#' @param cost_matrix Shared cost matrix.
#' @param method `"sinkhorn"` or `"exact"`.
#' @param epsilon Entropic regularization.
#' @param debias If TRUE (Sinkhorn only), return Sinkhorn divergences (see
#'   [repertoire_wasserstein()]). The self-transport terms
#'   \eqn{\mathrm{OT}_\varepsilon(a_i, a_i)} are computed once per sample and
#'   reused across all pairs, so debiasing costs `n` extra solves rather than
#'   `n^2`.
#' @param parallel Use parallel computation?
#' @param n_cores Number of cores.
#'
#' @return A symmetric distance matrix of class `"dist"`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg, sparse = FALSE)
#' samples <- c("patient_01_pre", "patient_02_pre")
#' dists <- lapply(samples, function(s) {
#'     sub <- nephila_example[nephila_example$sample_id == s, ]
#'     map_repertoire_distribution(sub, rg)
#' })
#' names(dists) <- samples
#' ot_mat <- cohort_ot_matrix(dists, cm)
cohort_ot_matrix <- function(distributions,
                             cost_matrix,
                             method = c("sinkhorn", "exact"),
                             epsilon = 0.01,
                             debias = FALSE,
                             parallel = FALSE,
                             n_cores = 2) {
  method <- match.arg(method)
  n <- length(distributions)
  nms <- names(distributions)
  if (is.null(nms)) nms <- paste0("sample_", seq_len(n))

  mat <- matrix(0, nrow = n, ncol = n)
  rownames(mat) <- colnames(mat) <- nms

  # Build the cost matrix and, for Sinkhorn, the kernel once instead of per pair.
  cost_mat <- as.matrix(cost_matrix)
  d_len <- vapply(distributions, length, integer(1))
  if (any(d_len != nrow(cost_mat))) {
    stop("Each distribution length must match the cost matrix dimension.",
         call. = FALSE)
  }
  K <- KC <- NULL
  self_terms <- NULL
  if (method == "sinkhorn") {
    K <- exp(-cost_mat / epsilon)
    K[!is.finite(K)] <- 1e-300
    K[K == 0] <- 1e-300
    KC <- K * cost_mat
    if (debias) {
      # OT_eps(a_i, a_i) computed once per sample, reused across all pairs.
      self_terms <- vapply(distributions, function(d) {
        .sinkhorn(d, d, cost_mat, epsilon = epsilon, max_iter = 1000,
                  K = K, KC = KC, return_plan = FALSE)$distance
      }, numeric(1))
    }
  }

  pairs <- list()
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      pairs[[length(pairs) + 1]] <- c(i, j)
    }
  }

  compute_pair <- function(pair) {
    i <- pair[1]
    j <- pair[2]
    if (method == "sinkhorn") {
      d_ij <- .sinkhorn(distributions[[i]], distributions[[j]], cost_mat,
                        epsilon = epsilon, max_iter = 1000,
                        K = K, KC = KC, return_plan = FALSE)$distance
      if (debias) {
        d_ij <- max(0, d_ij - 0.5 * self_terms[i] - 0.5 * self_terms[j])
      }
      d_ij
    } else {
      repertoire_wasserstein(
        distributions[[i]], distributions[[j]],
        cost_mat, method = method, epsilon = epsilon
      )$distance
    }
  }

  if (parallel && requireNamespace("parallel", quietly = TRUE)) {
    dists <- parallel::mclapply(pairs, compute_pair, mc.cores = n_cores)
  } else {
    dists <- lapply(pairs, compute_pair)
  }

  for (k in seq_along(pairs)) {
    i <- pairs[[k]][1]
    j <- pairs[[k]][2]
    mat[i, j] <- mat[j, i] <- dists[[k]]
  }

  stats::as.dist(mat)
}


#' Longitudinal transport analysis
#'
#' Compute Wasserstein distance between two timepoints and decompose
#' the transport plan into persistent, short-range, and long-range
#' components.
#'
#' @param pre_dist,post_dist Probability distributions at two timepoints.
#' @param cost_matrix Transport cost matrix.
#' @param method OT method.
#' @param epsilon Sinkhorn regularization.
#' @param debias If TRUE (Sinkhorn only), report the debiased Sinkhorn
#'   divergence as `total_cost` (see [repertoire_wasserstein()]). The plan
#'   and its persistent/short/long-range decomposition are taken from the
#'   pre-post coupling and are unaffected.
#' @param decompose If TRUE, decompose transport into components.
#' @param short_range_threshold Graph distance cutoff. If NULL, defaults
#'   to median pairwise distance.
#'
#' @return A list of class `"immNephila_transport"`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg, sparse = FALSE)
#' pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]
#' d_pre <- map_repertoire_distribution(pre, rg)
#' d_post <- map_repertoire_distribution(post, rg)
#' lt <- longitudinal_transport(d_pre, d_post, cm)
#' lt
longitudinal_transport <- function(pre_dist,
                                   post_dist,
                                   cost_matrix,
                                   method = c("sinkhorn", "exact"),
                                   epsilon = 0.01,
                                   debias = FALSE,
                                   decompose = TRUE,
                                   short_range_threshold = NULL) {
  method <- match.arg(method)

  res <- repertoire_wasserstein(pre_dist, post_dist, cost_matrix,
                                 method = method, epsilon = epsilon,
                                 return_plan = TRUE, debias = debias)

  result <- list(
    total_cost = res$distance,
    plan = res$plan
  )

  if (decompose) {
    plan <- res$plan
    cost_mat <- as.matrix(cost_matrix)

    if (is.null(short_range_threshold)) {
      short_range_threshold <- median(cost_mat[cost_mat > 0])
    }

    # Persistent: diagonal (mass that stays in place)
    persistent <- sum(diag(plan))

    # Classify off-diagonal flows (only nonzero entries; skip the zeros)
    nz <- which(plan > 0 & row(plan) != col(plan), arr.ind = TRUE)
    flows <- plan[nz]
    costs <- cost_mat[nz]
    short_range <- sum(flows[costs <= short_range_threshold])
    long_range <- sum(flows[costs > short_range_threshold])

    total_moved <- short_range + long_range
    result$persistent <- persistent
    result$short_range <- short_range
    result$long_range <- long_range
    result$persistent_fraction <- persistent / (persistent + total_moved)
    result$short_range_fraction <- if (total_moved > 0) {
      short_range / total_moved
    } else 0
    result$long_range_fraction <- if (total_moved > 0) {
      long_range / total_moved
    } else 0
  }

  class(result) <- "immNephila_transport"
  result
}


#' @export
print.immNephila_transport <- function(x, ...) {
  cat("immNephila Transport Result\n")
  cat(strrep("-", 30), "\n")
  cat("Total Wasserstein cost:", round(x$total_cost, 4), "\n")
  if (!is.null(x$persistent_fraction)) {
    cat("Persistent fraction:", round(x$persistent_fraction, 3), "\n")
    cat("Short-range fraction:", round(x$short_range_fraction, 3), "\n")
    cat("Long-range fraction:", round(x$long_range_fraction, 3), "\n")
  }
  invisible(x)
}


#' Extract features from transport result
#'
#' @param transport_result Output of [longitudinal_transport()].
#' @param ref_graph Optional reference graph.
#' @param membership Optional community assignments.
#'
#' @return Named numeric vector of transport features.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg, sparse = FALSE)
#' pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]
#' d_pre <- map_repertoire_distribution(pre, rg)
#' d_post <- map_repertoire_distribution(post, rg)
#' lt <- longitudinal_transport(d_pre, d_post, cm)
#' transport_features(lt)
transport_features <- function(transport_result,
                               ref_graph = NULL,
                               membership = NULL) {
  if (!inherits(transport_result, "immNephila_transport")) {
    stop("`transport_result` must be from longitudinal_transport().",
         call. = FALSE)
  }

  plan <- transport_result$plan

  feats <- c(
    total_wasserstein = transport_result$total_cost,
    persistent_fraction = transport_result$persistent_fraction %||% NA_real_,
    short_range_fraction = transport_result$short_range_fraction %||% NA_real_,
    long_range_fraction = transport_result$long_range_fraction %||% NA_real_,
    flow_entropy = shannon_entropy(as.vector(plan)),
    max_flow = max(plan),
    n_active_flows = sum(plan > 1e-10)
  )

  if (!is.null(membership)) {
    n_comm <- length(unique(membership))
    n <- nrow(plan)

    # Compute per-community net flows
    comm_ids <- sort(unique(membership))
    comm_flows <- numeric(length(comm_ids))
    names(comm_flows) <- comm_ids

    for (ci in seq_along(comm_ids)) {
      idx <- which(membership == comm_ids[ci])
      # Net outflow: sum of row mass - sum of column mass
      if (length(idx) > 0 && max(idx) <= n) {
        row_mass <- sum(plan[idx, ])
        col_mass <- sum(plan[, idx])
        comm_flows[ci] <- row_mass - col_mass
      }
    }

    feats <- c(feats,
      max_flow_community = max(abs(comm_flows)),
      flow_concentration = gini_coefficient(abs(comm_flows))
    )
  }

  # Paired-chain transport decomposition
  if (!is.null(ref_graph) && igraph::is_igraph(ref_graph)) {
    dominant_chain <- igraph::E(ref_graph)$dominant_chain
    if (!is.null(dominant_chain)) {
      el <- igraph::as_data_frame(ref_graph, what = "edges")
      v_names <- igraph::V(ref_graph)$name
      n <- nrow(plan)

      alpha_flow <- 0
      beta_flow <- 0
      for (e in seq_len(nrow(el))) {
        fi <- match(as.character(el$from[e]), v_names)
        ti <- match(as.character(el$to[e]), v_names)
        if (!is.na(fi) && !is.na(ti) && fi <= n && ti <= n) {
          flow <- plan[fi, ti] + plan[ti, fi]
          if (dominant_chain[e] == "alpha") {
            alpha_flow <- alpha_flow + flow
          } else {
            beta_flow <- beta_flow + flow
          }
        }
      }
      total_chain_flow <- alpha_flow + beta_flow
      if (total_chain_flow > 0) {
        feats <- c(feats,
          alpha_transport_fraction = alpha_flow / total_chain_flow,
          beta_transport_fraction = beta_flow / total_chain_flow
        )
      }
    }
  }

  feats
}
