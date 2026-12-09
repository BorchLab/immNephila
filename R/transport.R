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
#' @param normalize_v Normalise the V gene vocabulary before use (passed to
#'   [build_network()]). Default FALSE. The setting is stored on the returned
#'   graph as the `v_normalized` graph attribute.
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
                                  verbose = TRUE,
                                  normalize_v = FALSE) {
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

  # Resolve the caller's column names through the same alias table the
  # standardisation above applied to the data.
  seq_col       <- .canonical_col(seq_col, cohort_data)
  v_col         <- .canonical_col(v_col, cohort_data)
  seq_col_alpha <- .canonical_col(seq_col_alpha, cohort_data)
  v_col_alpha   <- .canonical_col(v_col_alpha, cohort_data)
  sample_col    <- .canonical_col(sample_col, cohort_data)
  count_col     <- .canonical_col(count_col, cohort_data)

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
      verbose = verbose,
      normalize_v = normalize_v
    )

    # Collapse sample_map onto the beta-backbone key.
    # sample_map is keyed on the full node (beta CDR3, alpha CDR3, and both
    # V genes), but build_network() collapsed it onto the beta key, so
    # several alpha variants can share one beta-backbone vertex. Take the
    # union of the sample sets over that beta key, and the most abundant
    # alpha variant as the representative alpha annotation. Matching on beta
    # CDR3 alone took an arbitrary first row for all three attributes.
    beta_key_cols <- c(seq_col, if (filter_v) v_col else NULL)
    sm <- data.table::copy(data.table::as.data.table(sample_map))
    data.table::setorderv(sm, "total_count", order = -1L)
    alpha_cols <- intersect(c(seq_col_alpha, v_col_alpha), names(sm))
    beta_map <- sm[, c(
      list(samples = list(unique(unlist(samples, use.names = FALSE)))),
      lapply(.SD, function(x) x[[1L]])
    ), by = beta_key_cols, .SDcols = alpha_cols]

    match_idx <- .match_reference_key(
      g, beta_map,
      seq_col = seq_col,
      v_col   = if (filter_v) v_col else NULL
    )

    # Alpha annotation in vertex order. .modulate_weights_alpha() needs this
    # and not sample_map's own column. sample_map holds one row per full
    # node, so it is longer than the vertex set whenever several alpha
    # variants share a beta node, and alpha edge indices computed on it then
    # address a different set of things than the graph's vertex indices do.
    alpha_by_vertex <- beta_map[[seq_col_alpha]][match_idx]
    v_alpha_by_vertex <- if (!is.null(v_col_alpha) &&
                             v_col_alpha %in% names(beta_map)) {
      beta_map[[v_col_alpha]][match_idx]
    } else NULL

    # Add alpha vertex attributes
    igraph::V(g)$cdr3_aa_alpha <- alpha_by_vertex
    if (!is.null(v_alpha_by_vertex)) {
      igraph::V(g)$v_gene_alpha <- v_alpha_by_vertex
    }
    igraph::V(g)$samples <- beta_map$samples[match_idx]

    # Modulate weights with alpha similarity
    if (lambda > 0 && igraph::ecount(g) > 0) {
      if (verbose) message("Modulating edge weights with alpha chain...")
      g <- .modulate_weights_alpha(
        g = g,
        alpha_seqs = alpha_by_vertex,
        v_genes_alpha = if (filter_v) v_alpha_by_vertex else NULL,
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
      verbose = verbose,
      normalize_v = normalize_v
    )

    # Add samples attribute.
    # sample_map is keyed on (seq_col, v_col) when filter_v = TRUE, and the
    # graph carries one vertex per (cdr3_aa, v_gene). Matching on cdr3_aa
    # alone broadcast the first V-variant's sample set across every
    # V-variant of a multi-V CDR3, so match on the full key.
    match_idx <- .match_reference_key(
      g, sample_map,
      seq_col = seq_col,
      v_col   = if (filter_v) v_col else NULL
    )
    igraph::V(g)$samples <- sample_map$samples[match_idx]
  }

  # Provenance. The `samples` vertex attribute written before 0.99.2 was
  # keyed on the sequence alone, so every V-variant of a multi-V sequence
  # inherited the first variant's donor set. A stored .rds carried no record
  # of that, and the only way to detect it was to re-derive the vertex set.
  # These stamps let validate_reference_graph() answer it from the object.
  g <- igraph::set_graph_attr(
    g, "samples_key", if (filter_v) "cdr3_aa+v_gene" else "cdr3_aa"
  )
  g <- igraph::set_graph_attr(g, "v_normalized", isTRUE(normalize_v))
  g <- igraph::set_graph_attr(g, "reference_built_by",
                              "build_reference_graph")
  g <- igraph::set_graph_attr(g, "immNephila_version",
                              as.character(utils::packageVersion("immNephila")))

  g
}


#' Match reference-graph vertices back to their source key
#'
#' A reference graph built with `filter_v = TRUE` carries one vertex per
#' (sequence, V gene) pair, and those pairs sit in disjoint V blocks. Matching
#' vertices to a keyed table on sequence alone silently broadcasts the first
#' V-variant's row across every V-variant of a multi-V sequence. This builds
#' the composite key on both sides and matches on that.
#'
#' @param g igraph reference graph.
#' @param tbl data.frame or data.table holding the key columns.
#' @param seq_col Sequence column name in `tbl`.
#' @param v_col V-gene column name in `tbl`, or NULL for a sequence-only key.
#' @param seq_attr Vertex attribute holding the sequence.
#' @param v_attr Vertex attribute holding the V gene.
#' @return Integer vector of row indices into `tbl`, one per vertex.
#' @keywords internal
#' @noRd
.match_reference_key <- function(g, tbl,
                                 seq_col,
                                 v_col = NULL,
                                 seq_attr = "cdr3_aa",
                                 v_attr = "v_gene") {
  g_seq <- igraph::vertex_attr(g, seq_attr)
  if (is.null(g_seq)) g_seq <- igraph::V(g)$name
  g_v <- if (!is.null(v_col)) igraph::vertex_attr(g, v_attr) else NULL

  if (is.null(v_col) || is.null(g_v) || !v_col %in% names(tbl)) {
    return(match(g_seq, tbl[[seq_col]]))
  }
  # "\r" cannot occur in an amino-acid string or a V-gene name, so it is a
  # safe separator for a composite key.
  match(
    paste(g_seq, g_v, sep = "\r"),
    paste(tbl[[seq_col]], tbl[[v_col]], sep = "\r")
  )
}


#' Modulate beta-backbone edge weights with alpha-chain similarity
#'
#' For each edge in the beta-backbone graph, compute alpha-chain
#' distance and apply the modulation formula:
#' \code{weight = sim_beta * (1 + lambda * sim_alpha)}
#'
#' @param g igraph object (beta-backbone).
#' @param alpha_seqs Character vector of alpha CDR3 sequences, one per
#'   vertex and in vertex order. Must have length \code{vcount(g)}: the
#'   alpha edge list is computed on this vector, so its indices and the
#'   graph's vertex indices have to mean the same thing.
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
  if (length(alpha_seqs) != igraph::vcount(g)) {
    stop("alpha_seqs has length ", length(alpha_seqs), " but the graph has ",
         igraph::vcount(g), " vertices. It must hold one alpha sequence per ",
         "vertex, in vertex order, because the alpha edge list is indexed ",
         "against it.", call. = FALSE)
  }
  if (!is.null(v_genes_alpha) &&
      length(v_genes_alpha) != igraph::vcount(g)) {
    stop("v_genes_alpha has length ", length(v_genes_alpha), " but the graph ",
         "has ", igraph::vcount(g), " vertices.", call. = FALSE)
  }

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
    # Coerce before pmin(). build_edge_list() returns integer endpoints on
    # the V-blocked path and character ones on the ungrouped path, and
    # pmin() on character orders lexicographically, so "10" sorts below "9"
    # and the key stops matching the integer one built below.
    a_from <- as.integer(el_alpha$from)
    a_to <- as.integer(el_alpha$to)
    el_alpha$key <- paste(pmin(a_from, a_to), pmax(a_from, a_to), sep = "_")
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
#'   Monte-Carlo noise of a single subsample. See the Rarefaction section for
#'   what it does to a distance computed afterwards.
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
#' @section Rarefaction:
#' When `rarefy_reps > 1` the draws are averaged \emph{before} the
#' distribution is returned, so the averaged occupancy is denser than any
#' single draw. Measured on a real cohort, raising `rarefy_reps` from 1 to 5
#' tripled the nonzero bins, 42.6 to 129.3, and shortened every transport
#' distance, 6.0738 to 4.6919. That is a valid point estimate, but it means
#' \strong{distances computed at different `rarefy_reps` are not
#' comparable}: averaging belongs after the distance, not before it. Use one
#' `rarefy_reps` for every arm of a comparison. The estimator whose average
#' is the average of distances is `rarefy_reps = 1` with the distance
#' averaged over repeated calls, which is how [depth_sensitivity()] is built;
#' [rarefy_counts()] with `reps > 1` returns the draws for that purpose.
#'
#' @param normalize_v Pass both the reference's and the query's V gene names
#'   through [normalize_v_gene()] before matching. Default FALSE, which
#'   matches on the gene string exactly as written. Set TRUE when the
#'   reference and the query come from different annotation pipelines, for
#'   instance an IMGT-style reference (`TRBV9-1`) and an Adaptive immunoSeq
#'   query (`TRBV02-01`), which otherwise match nothing at all. A vocabulary
#'   check warns when the two barely intersect, whatever this is set to.
#'
#' @return Named numeric vector, a probability distribution over graph
#'   nodes (or communities).
#'
#'   The names identify a coordinate, which is not the same as a sequence.
#'   When the reference carries a V gene and `v_col` is in use there is one
#'   node per (sequence, V gene), so the names are the composite key
#'   `paste(cdr3, v_gene, sep = "\r")`; the sequence alone named several
#'   coordinates and indexing by it silently returned the first. Otherwise
#'   the names are the sequences. `ref_cdr3` and `ref_v_gene` attributes hold
#'   the components so they need no parsing, and positional indexing is
#'   always safe. With `membership` the names are the community ids.
#'
#'   Three further attributes record what the mapping dropped, because
#'   sequences missing from the reference never enter the distribution:
#'   * `frac_unmatched`: fraction of input rows with no reference node.
#'     This is a nuisance covariate, not a privateness statistic: against a
#'     reference built from the same donors every clonotype maps by
#'     construction, so it is identically zero. Use [private_fraction()] for
#'     the leave-one-out quantity it is often mistaken for.
#'   * `mass_unmatched`: fraction of total count on those rows.
#'   * `n_matched`: number of input rows that mapped.
#'
#'   Read them with [unmatched_mass()]. The dropped mass differs between
#'   samples and between cross-validation folds, so treat it as a nuisance
#'   variable and adjust for it downstream. Attributes do not survive
#'   subsetting, so extract them before manipulating the vector.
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
                                        normalize = TRUE,
                                        normalize_v = FALSE) {
  if (!igraph::is_igraph(ref_graph)) {
    stop("`ref_graph` must be an igraph object.", call. = FALSE)
  }

  # Extract and standardise input
  if (.needs_extraction(patient_data)) {
    patient_data <- .extract_input(patient_data, chains = chains)
  } else if (is.data.frame(patient_data)) {
    patient_data <- .standardize_colnames(as.data.frame(patient_data))
  }

  # Resolve the caller's column names through the same alias table. `v_col`
  # in particular is tested against names(patient_data) below, and the
  # standardisation above may already have renamed its column.
  seq_col   <- .canonical_col(seq_col, patient_data)
  v_col     <- .canonical_col(v_col, patient_data)
  count_col <- .canonical_col(count_col, patient_data)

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

  # Map patient clonotypes to reference nodes.
  # A reference built with filter_v = TRUE carries one vertex per
  # (cdr3_aa, v_gene) pair, and those pairs sit in disjoint V blocks.
  # Matching on cdr3_aa alone deposited a clonotype's mass on the first
  # V-variant node, which is in the wrong block, wrong component and wrong
  # community, and it counted a (cdr3, V) pair absent from the reference as
  # matched, understating frac_unmatched. Use the V gene whenever both the
  # reference and the patient data carry it.
  ref_v <- igraph::vertex_attr(ref_graph, "v_gene")
  use_v <- !is.null(v_col) && !is.null(ref_v) &&
    v_col %in% names(patient_data)
  if (use_v) {
    patient_v <- patient_data[[v_col]]
    # Two sources written in different styles match nothing and say nothing
    # about it, so the check is not optional. Under `normalize_v = TRUE` it
    # reports only a gap normalisation cannot close, because telling the
    # caller to pass the argument they just passed is noise.
    .check_v_vocabulary(patient_v, ref_v, normalized = isTRUE(normalize_v))
    if (isTRUE(normalize_v)) {
      ref_v     <- normalize_v_gene(ref_v)
      patient_v <- normalize_v_gene(patient_v)
    }
    ref_key     <- paste(ref_seqs, ref_v, sep = "\r")
    patient_key <- paste(patient_seqs, patient_v, sep = "\r")
  } else {
    ref_key     <- ref_seqs
    patient_key <- patient_seqs
  }
  # Name the result by whatever key actually identifies a coordinate. Under
  # filter_v = TRUE there is one vertex per (sequence, V gene), so the
  # sequence alone named several coordinates and indexing by name silently
  # returned the first of them. The composite key is unique and keeps the
  # sequence legible; the components are attached below so a caller can
  # split them without parsing.
  node_names <- ref_key

  match_idx <- match(patient_key, ref_key)
  matched <- !is.na(match_idx)

  n_unmatched <- sum(!matched)
  frac_unmatched <- n_unmatched / length(patient_seqs)
  total_count <- sum(patient_counts)
  mass_unmatched <- if (total_count > 0) {
    sum(patient_counts[!matched]) / total_count
  } else {
    NA_real_
  }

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
  names(dist_vec) <- node_names

  hit <- rowsum(as.numeric(patient_counts[matched]), match_idx[matched],
                reorder = FALSE)
  dist_vec[as.integer(rownames(hit))] <- hit[, 1]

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
    names(dist_vec) <- node_names
  }

  # Aggregate to community level if membership provided
  if (!is.null(membership)) {
    if (length(membership) != n_ref) {
      stop("membership length (", length(membership),
           ") must equal the number of reference nodes (", n_ref, ").",
           call. = FALSE)
    }
    comm_ids <- sort(unique(membership))
    comm_sum <- rowsum(as.numeric(dist_vec), match(membership, comm_ids),
                       reorder = TRUE)
    dist_vec <- stats::setNames(comm_sum[, 1], comm_ids)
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

  attr(dist_vec, "ref_cdr3") <- ref_seqs
  attr(dist_vec, "ref_v_gene") <- ref_v
  attr(dist_vec, "frac_unmatched") <- frac_unmatched
  attr(dist_vec, "mass_unmatched") <- mass_unmatched
  attr(dist_vec, "n_matched") <- sum(matched)
  dist_vec
}


#' Mass dropped when mapping a repertoire onto the reference
#'
#' [map_repertoire_distribution()] keeps only sequences that are nodes of the
#' reference graph and renormalises what is left. This returns how much was
#' dropped, so it can enter a model as a covariate.
#'
#' @param x A distribution from [map_repertoire_distribution()], or a list of
#'   them.
#' @param type `"mass"` for the count-weighted fraction (default) or `"rows"`
#'   for the fraction of input rows.
#'
#' @return A single number in \[0, 1\], or a named numeric vector for a list.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' d <- map_repertoire_distribution(sub, rg)
#' unmatched_mass(d)
unmatched_mass <- function(x, type = c("mass", "rows")) {
  type <- match.arg(type)
  key <- if (type == "mass") "mass_unmatched" else "frac_unmatched"
  one <- function(d) {
    val <- attr(d, key, exact = TRUE)
    if (is.null(val)) {
      stop("No `", key, "` attribute. `x` must come straight from ",
           "map_repertoire_distribution(); subsetting drops it.",
           call. = FALSE)
    }
    val
  }
  if (is.list(x)) vapply(x, one, numeric(1)) else one(x)
}


#' Compute Wasserstein distance between two repertoire distributions
#'
#' @section What `distance` is:
#' The Sinkhorn solver finds the coupling \eqn{P = \mathrm{diag}(u) K
#' \mathrm{diag}(v)} with \eqn{K = \exp(-C/\varepsilon)}. Two numbers come
#' out of it.
#'
#' * `transport_cost` is \eqn{\langle P, C \rangle}, the cost of moving mass
#'   under that coupling.
#' * The entropic objective is \eqn{\mathrm{OT}_\varepsilon(a, b) =
#'   \langle P, C \rangle + \varepsilon\,\mathrm{KL}(P \,\|\, a \otimes b)
#'   = \langle a, f \rangle + \langle b, g \rangle} with potentials
#'   \eqn{f = -\varepsilon \log(Kv)} and \eqn{g = -\varepsilon \log(K^\top u)}.
#'
#' With `debias = TRUE`, `distance` is the Sinkhorn divergence
#' \eqn{S = \mathrm{OT}_\varepsilon(a, b) - \tfrac{1}{2}
#' \mathrm{OT}_\varepsilon(a, a) - \tfrac{1}{2}\mathrm{OT}_\varepsilon(b, b)}
#' built from the entropic objective. That is the quantity for which
#' \eqn{S(a, a) = 0} and \eqn{S \geq 0} hold (for a positive definite
#' kernel). Subtracting self terms from \eqn{\langle P, C \rangle} instead
#' has no such guarantee. A negative divergence is reported with a warning,
#' never clamped silently. With `debias = FALSE`, `distance` equals
#' `transport_cost`.
#'
#' @section Choosing epsilon:
#' `epsilon` is in the units of the cost, and only its ratio to the cost
#' matters. The default `NULL` sets it to 5 percent of the median positive
#' cost (5 percent of `max_dist` for a truncated cost), which converges in a
#' few hundred iterations. The value used is returned as `epsilon`. Distances
#' are only comparable at the same `epsilon`, so within one cohort either use
#' one shared cost or pass a number. A very small `epsilon` approaches
#' unregularised transport and needs thousands of iterations, and once
#' `max(cost) / epsilon` passes about 700 the kernel
#' \eqn{\exp(-C/\varepsilon)} underflows to zero. That case is an error, not
#' a silent cap. Always check `converged`.
#'
#' @param dist_a,dist_b Probability distributions from
#'   [map_repertoire_distribution()].
#' @param cost_matrix Transport cost from [compute_graph_distances()]: a
#'   dense matrix or a truncated sparse cost.
#' @param method `"sinkhorn"` (fast approximation) or `"exact"`. `"exact"`
#'   needs a dense cost.
#' @param epsilon Entropic regularization for Sinkhorn, in cost units. NULL
#'   picks 5 percent of the median cost. See "Choosing epsilon".
#' @param max_iter Maximum Sinkhorn iterations.
#' @param return_plan If TRUE, return the optimal coupling. For a truncated
#'   cost this is an `"immNephila_sparse_plan"` that stores near-pair flows
#'   and keeps far flows in factored form.
#' @param debias If TRUE (default, Sinkhorn only), return the Sinkhorn
#'   divergence. The raw entropic cost has
#'   \eqn{\mathrm{OT}_\varepsilon(a, a) \neq 0}, and that bias grows with
#'   marginal entropy and therefore correlates with repertoire depth. Ignored
#'   for `method = "exact"` (already unbiased).
#' @param tol Convergence tolerance on the L1 error of the marginals.
#'
#' @return A list with `distance`, `transport_cost`, `converged`,
#'   `iterations`, `epsilon` (the value used) and optionally `plan`.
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
#' cm <- compute_graph_distances(rg)
#' res <- repertoire_wasserstein(d1, d2, cm, epsilon = 0.5)
#' res$distance
repertoire_wasserstein <- function(dist_a,
                                   dist_b,
                                   cost_matrix,
                                   method = c("sinkhorn", "exact"),
                                   epsilon = NULL,
                                   max_iter = 5000,
                                   return_plan = FALSE,
                                   debias = TRUE,
                                   tol = 1e-6) {
  method <- match.arg(method)

  if (length(dist_a) != length(dist_b)) {
    stop("Distributions must have the same length.", call. = FALSE)
  }
  n <- length(dist_a)

  if (.cost_n(cost_matrix) != n) {
    stop("Cost matrix dimensions must match distribution length.",
         call. = FALSE)
  }

  sum_a <- sum(dist_a)
  sum_b <- sum(dist_b)
  if (abs(sum_a - 1) > 0.01 || abs(sum_b - 1) > 0.01) {
    stop("Distributions must sum to approximately 1. ",
         "Got sums: ", round(sum_a, 4), " and ", round(sum_b, 4),
         call. = FALSE)
  }
  if (any(dist_a < 0) || any(dist_b < 0)) {
    stop("Distributions must be non-negative.", call. = FALSE)
  }
  a <- as.numeric(dist_a) / sum_a
  b <- as.numeric(dist_b) / sum_b

  if (method == "exact") {
    if (!requireNamespace("transport", quietly = TRUE)) {
      stop("Package 'transport' required for exact Wasserstein. ",
           "Install with: install.packages('transport')", call. = FALSE)
    }
    if (inherits(cost_matrix, "immNephila_truncated_cost") ||
        inherits(cost_matrix, "immNephila_ot_kernel")) {
      stop("`method = \"exact\"` needs a dense cost matrix.", call. = FALSE)
    }
    .check_dense(n, n, what = "Exact transport on a dense cost",
                 hint = "Use `method = \"sinkhorn\"` with a truncated cost.")
    cost_mat <- as.matrix(cost_matrix)
    # Exact discrete OT on the actual masses. The plan is solved once and the
    # distance derived from it, so the two are mutually consistent.
    tplan <- transport::transport(a, b, p = 1, costm = cost_mat,
                                  method = "networkflow")
    distance <- sum(tplan$mass * cost_mat[cbind(tplan$from, tplan$to)])
    out <- list(distance = distance, transport_cost = distance,
                converged = TRUE, iterations = NA_integer_,
                marginal_error = 0,
                epsilon = NA_real_)
    attr(out, "epsilon") <- NA_real_
    if (return_plan) {
      m <- matrix(0, n, n)
      m[cbind(tplan$from, tplan$to)] <- tplan$mass
      out$plan <- m
    }
    return(out)
  }

  # The kernel is built once and shared by the a-b solve and both self terms
  op <- .as_ot_kernel(cost_matrix, epsilon)
  same <- isTRUE(all.equal(a, b, tolerance = 0))

  if (same && op$symmetric) {
    # a against itself: the symmetric solver gives the coupling directly and
    # the divergence is 0 by definition
    res <- .sinkhorn_self(op, cbind(a), max_iter = max_iter, tol = tol)
    converged <- res$converged
    distance <- if (debias) 0 else res$cost
  } else {
    res <- .sinkhorn_solve(op, cbind(a), cbind(b), max_iter = max_iter,
                           tol = tol)
    converged <- res$converged
    if (debias && same) {
      distance <- 0
    } else if (debias) {
      self <- .sinkhorn_self(op, cbind(a, b), max_iter = max_iter, tol = tol)
      converged <- converged && self$converged
      distance <- .sinkhorn_divergence(res$dual, self$dual[1], self$dual[2],
                                       warn = converged)
    } else {
      distance <- res$cost
    }
  }

  marginal_error <- max(res$err)

  if (!converged) {
    # Small epsilon is the transport regime and needs the most iterations, so
    # the one setting where the result is a genuine transport distance is the
    # one that warns. Report the error reached and say whether it matters,
    # and carry a class so a loop can count these instead of emitting one
    # warning per pair.
    rlang::warn(
      paste0("Sinkhorn did not converge in ", max_iter,
             " iterations (marginal error ", signif(marginal_error, 3),
             ", tol ", signif(tol, 3), "). ",
             if (marginal_error < 1e-3) {
               "An error this size is usually negligible against the distance."
             } else {
               "An error this size is large; treat the distance as unreliable."
             },
             " Raise `max_iter`, or `epsilon`."),
      class = "immNephila_sinkhorn_nonconvergence"
    )
  }

  out <- list(distance = unname(distance), transport_cost = unname(res$cost),
              converged = converged, iterations = res$iter,
              marginal_error = marginal_error,
              epsilon = op$epsilon)
  if (return_plan) {
    out$plan <- .sinkhorn_plan(op, res$U[, 1], res$V[, 1], a, b)
  }
  # Also an attribute, because cohort_ot_matrix() returns a `dist` and can
  # only carry it that way, and code written against one convention silently
  # recorded NA under the other.
  attr(out, "epsilon") <- op$epsilon
  out
}


#' Compute pairwise Wasserstein distances across a cohort
#'
#' The kernel is built once. Pairs are then solved in batches: the scalings
#' of a batch are stored as columns of one matrix, so each Sinkhorn iteration
#' is a matrix-matrix product over the whole batch.
#'
#' @param distributions Named list of probability distributions.
#' @param cost_matrix Shared cost: a dense matrix or a truncated sparse cost
#'   from [compute_graph_distances()].
#' @param method `"sinkhorn"` or `"exact"`.
#' @param epsilon Entropic regularization, in cost units. NULL picks 5
#'   percent of the median cost. See [repertoire_wasserstein()].
#' @param max_iter Maximum Sinkhorn iterations.
#' @param debias If TRUE (default, Sinkhorn only), return Sinkhorn divergences
#'   (see [repertoire_wasserstein()]). The self-transport terms
#'   \eqn{\mathrm{OT}_\varepsilon(a_i, a_i)} are computed once per sample and
#'   reused across all pairs, so debiasing costs `n` extra solves rather than
#'   `n^2`.
#' @param parallel Use parallel computation over batches (forked workers)?
#' @param n_cores Number of cores.
#' @param batch_size Number of pairs solved together.
#' @param tol Convergence tolerance on the L1 error of the marginals.
#'
#' @return A symmetric distance matrix of class `"dist"`. The attribute
#'   `n_not_converged` counts batches that hit `max_iter`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg)
#' samples <- c("patient_01_pre", "patient_02_pre")
#' dists <- lapply(samples, function(s) {
#'     sub <- nephila_example[nephila_example$sample_id == s, ]
#'     map_repertoire_distribution(sub, rg)
#' })
#' names(dists) <- samples
#' ot_mat <- cohort_ot_matrix(dists, cm, epsilon = 0.5)
cohort_ot_matrix <- function(distributions,
                             cost_matrix,
                             method = c("sinkhorn", "exact"),
                             epsilon = NULL,
                             max_iter = 5000,
                             debias = TRUE,
                             parallel = FALSE,
                             n_cores = 2,
                             batch_size = 32,
                             tol = 1e-6) {
  method <- match.arg(method)
  n <- length(distributions)
  nms <- names(distributions)
  if (is.null(nms)) nms <- paste0("sample_", seq_len(n))

  mat <- matrix(0, nrow = n, ncol = n)
  rownames(mat) <- colnames(mat) <- nms

  d_len <- vapply(distributions, length, integer(1))
  if (any(d_len != .cost_n(cost_matrix))) {
    stop("Each distribution length must match the cost matrix dimension.",
         call. = FALSE)
  }
  if (n < 2) return(stats::as.dist(mat))

  pairs <- utils::combn(n, 2)
  use_parallel <- parallel && requireNamespace("parallel", quietly = TRUE)
  run <- function(X, FUN) {
    if (use_parallel) {
      parallel::mclapply(X, FUN, mc.cores = n_cores)
    } else {
      lapply(X, FUN)
    }
  }

  n_bad <- 0L
  if (method == "exact") {
    dists <- run(seq_len(ncol(pairs)), function(k) {
      repertoire_wasserstein(distributions[[pairs[1, k]]],
                             distributions[[pairs[2, k]]],
                             cost_matrix, method = "exact")$distance
    })
    vals <- unlist(dists)
  } else {
    op <- .as_ot_kernel(cost_matrix, epsilon)
    A <- vapply(distributions, function(d) as.numeric(d) / sum(d),
                numeric(op$n))

    self_terms <- NULL
    if (debias) {
      self <- .sinkhorn_self(op, A, max_iter = max_iter, tol = tol)
      self_terms <- self$dual
      if (!self$converged) n_bad <- n_bad + 1L
    }

    batches <- split(seq_len(ncol(pairs)),
                     ceiling(seq_len(ncol(pairs)) / batch_size))
    solved <- run(batches, function(idx) {
      res <- .sinkhorn_solve(op, A[, pairs[1, idx], drop = FALSE],
                             A[, pairs[2, idx], drop = FALSE],
                             max_iter = max_iter, tol = tol)
      list(value = if (debias) res$dual else res$cost,
           converged = res$converged)
    })
    vals <- unlist(lapply(solved, `[[`, "value"))
    n_bad <- n_bad + sum(!vapply(solved, `[[`, logical(1), "converged"))
    if (debias) {
      vals <- .sinkhorn_divergence(vals, self_terms[pairs[1, ]],
                                   self_terms[pairs[2, ]], warn = n_bad == 0)
    }
    if (n_bad > 0) {
      warning(n_bad, " Sinkhorn batch(es) did not converge in ", max_iter,
              " iterations. Raise `epsilon` or `max_iter`.", call. = FALSE)
    }
  }

  mat[t(pairs)] <- vals
  mat[t(pairs[2:1, , drop = FALSE])] <- vals
  out <- stats::as.dist(mat)
  attr(out, "n_not_converged") <- n_bad
  if (method == "sinkhorn") attr(out, "epsilon") <- op$epsilon
  out
}


#' Longitudinal transport analysis
#'
#' Compute Wasserstein distance between two timepoints and decompose
#' the transport plan into persistent, short-range, and long-range
#' components.
#'
#' @param pre_dist,post_dist Probability distributions at two timepoints.
#' @param cost_matrix Transport cost: a dense matrix or a truncated sparse
#'   cost from [compute_graph_distances()].
#' @param method OT method.
#' @param epsilon Sinkhorn regularization, in cost units. NULL picks 5
#'   percent of the median cost. See [repertoire_wasserstein()].
#' @param debias If TRUE (default, Sinkhorn only), report the debiased
#'   Sinkhorn divergence as `total_cost` (see [repertoire_wasserstein()]).
#'   The plan and its persistent/short/long-range decomposition are taken
#'   from the pre-post coupling and are unaffected. The cost of that coupling
#'   is always returned as `transport_cost`.
#' @param decompose If TRUE, decompose transport into persistent,
#'   short-range and long-range components. The split is descriptive and
#'   needs a between-sample control to be interpretable. Measured on a real
#'   longitudinal cohort: the short-range component, which is the part the
#'   graph supplies, does not separate same-donor from different-donor pairs
#'   (Wilcoxon p = 0.1249), and the persistent component tracks plain
#'   clonotype overlap at Spearman 0.9382. Compare each component against
#'   different-donor pairs from the same timepoints before reading a
#'   within-donor change into it; [constant_cost_control()] is the matching
#'   control for the graph's contribution.
#' @param short_range_threshold Graph distance cutoff. If NULL, defaults
#'   to the median positive cost for a dense cost. For a truncated cost the
#'   default counts every stored near pair as short range and every far pair
#'   (cost equal to `max_dist`) as long range.
#' @param max_iter,tol Passed to [repertoire_wasserstein()].
#'
#' @return A list of class `"immNephila_transport"`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg)
#' pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]
#' d_pre <- map_repertoire_distribution(pre, rg)
#' d_post <- map_repertoire_distribution(post, rg)
#' lt <- longitudinal_transport(d_pre, d_post, cm, epsilon = 0.5)
#' lt
longitudinal_transport <- function(pre_dist,
                                   post_dist,
                                   cost_matrix,
                                   method = c("sinkhorn", "exact"),
                                   epsilon = NULL,
                                   debias = TRUE,
                                   decompose = TRUE,
                                   short_range_threshold = NULL,
                                   max_iter = 5000,
                                   tol = 1e-6) {
  method <- match.arg(method)

  res <- repertoire_wasserstein(pre_dist, post_dist, cost_matrix,
                                 method = method, epsilon = epsilon,
                                 max_iter = max_iter, tol = tol,
                                 return_plan = TRUE, debias = debias)

  result <- list(
    total_cost = res$distance,
    transport_cost = res$transport_cost,
    converged = res$converged,
    epsilon = res$epsilon,
    plan = res$plan
  )

  if (decompose) {
    parts <- .plan_decompose(res$plan, cost_matrix, short_range_threshold)
    persistent <- parts$persistent
    short_range <- parts$short_range
    long_range <- parts$long_range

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


#' @exportS3Method print immNephila_transport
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
#' Works on dense and sparse plans. Community net flow is the row marginal
#' minus the column marginal summed over the community, so it needs only the
#' two marginals and never a pass over the plan.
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
#' cm <- compute_graph_distances(rg)
#' pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]
#' d_pre <- map_repertoire_distribution(pre, rg)
#' d_post <- map_repertoire_distribution(post, rg)
#' lt <- longitudinal_transport(d_pre, d_post, cm, epsilon = 0.5)
#' transport_features(lt)
transport_features <- function(transport_result,
                               ref_graph = NULL,
                               membership = NULL) {
  if (!inherits(transport_result, "immNephila_transport")) {
    stop("`transport_result` must be from longitudinal_transport().",
         call. = FALSE)
  }

  plan <- transport_result$plan
  n <- dim(plan)[1]

  feats <- c(
    total_wasserstein = transport_result$total_cost,
    persistent_fraction = transport_result$persistent_fraction %||% NA_real_,
    short_range_fraction = transport_result$short_range_fraction %||% NA_real_,
    long_range_fraction = transport_result$long_range_fraction %||% NA_real_,
    .plan_stats(plan)
  )

  if (!is.null(membership)) {
    # Net outflow per community: sum of row mass - sum of column mass
    marg <- .plan_marginals(plan)
    in_plan <- seq_along(membership) <= n
    comm_ids <- sort(unique(membership))
    comm_flows <- numeric(length(comm_ids))
    net <- rowsum((marg$row - marg$col)[seq_len(sum(in_plan))],
                  match(membership[in_plan], comm_ids), reorder = TRUE)
    comm_flows[as.integer(rownames(net))] <- net[, 1]

    feats <- c(feats,
      max_flow_community = max(abs(comm_flows)),
      flow_concentration = gini_coefficient(abs(comm_flows))
    )
  }

  # Paired-chain transport decomposition
  if (!is.null(ref_graph) && igraph::is_igraph(ref_graph)) {
    dominant_chain <- igraph::E(ref_graph)$dominant_chain
    if (!is.null(dominant_chain)) {
      el <- igraph::as_edgelist(ref_graph, names = FALSE)
      ok <- el[, 1] <= n & el[, 2] <= n
      flow <- numeric(nrow(el))
      flow[ok] <- .plan_lookup(plan, el[ok, 1], el[ok, 2]) +
        .plan_lookup(plan, el[ok, 2], el[ok, 1])
      is_alpha <- dominant_chain == "alpha"
      alpha_flow <- sum(flow[ok & is_alpha])
      beta_flow <- sum(flow[ok & !is_alpha])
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
