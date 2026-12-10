#' Build a TCR sequence-similarity network
#'
#' Constructs a TCR/BCR sequence-similarity network as an igraph object.
#' Edges connect sequences whose pairwise distance is within a specified
#' threshold, with optional V-gene and J-gene partitioning for
#' computational efficiency.
#'
#' When \code{chain_mode = "paired"}, both alpha and beta CDR3 columns
#' must be present. Edges are computed independently for each chain and
#' combined according to \code{edge_rule}. Each edge carries per-chain
#' distances and a \code{dominant_chain} attribute indicating which chain
#' drove the connection.
#'
#' @param data Input repertoire data.
#'
#'   Accepted formats:
#'   \itemize{
#'     \item A \code{data.frame} or \code{data.table} with columns for CDR3
#'       sequences and (optionally) V gene, count, and sample metadata.
#'       Column names are automatically standardised from common conventions
#'       (scRepertoire, AIRR, immApex).
#'     \item A \strong{Seurat} or \strong{SingleCellExperiment} object
#'       containing TCR/BCR annotations in the cell metadata. CDR3 and V gene
#'       information is extracted via \code{immApex::getIR()}.
#'     \item The output of \code{scRepertoire::combineTCR()} or
#'       \code{scRepertoire::combineBCR()} (a named list of data.frames).
#'       Sample identities are derived from list names.
#'   }
#' @param chains Chain to extract when \code{data} is a Seurat,
#'   SingleCellExperiment, or combineTCR/combineBCR list: \code{"TRB"}
#'   (default), \code{"TRA"}, \code{"Heavy"}, or \code{"Light"}. Ignored
#'   when \code{data} is a data.frame.
#' @param group.by Metadata column in single-cell objects to use as
#'   sample identifier (e.g. \code{"orig.ident"}). Ignored for data.frame
#'   input. The extracted column is mapped to the \code{sample_id} column.
#' @param seq_col Column name(s) for CDR3 amino acid sequences. A single
#'   string for single-chain mode. For paired mode, a length-2 character
#'   vector: \code{c("cdr3_aa_alpha", "cdr3_aa_beta")}.
#' @param v_col Column name(s) for V gene annotations. A single string
#'   for single-chain mode. For paired mode, a length-2 character vector:
#'   \code{c("v_gene_alpha", "v_gene_beta")}.
#' @param j_col Column name for J gene annotations (character). Required
#'   when \code{filter_j = TRUE}.
#' @param id_col Optional column name for unique clonotype identifiers. If
#'   NULL, auto-generated from row indices.
#' @param count_col Optional column name for clonotype counts/frequencies.
#'   Stored as vertex attribute.
#' @param filter_v Logical. If TRUE, only compute edges between sequences
#'   sharing the same V gene. Default TRUE.
#' @param block_by Optional explicit blocking, replacing the V/J key. A vector
#'   with one entry per deduplicated sequence, or a list of such vectors whose
#'   passes are unioned. See [build_edge_list()], which documents what blocking
#'   does to the meaning of an edge. When supplied, the `block` vertex
#'   attribute records it and `summarize_network()` reads it for the
#'   block-aware component fractions.
#' @param filter_j Logical. If TRUE, only compute edges between sequences
#'   sharing the same J gene. Default FALSE.
#' @param weight_mode Edge weighting strategy: \code{"binary"} (unweighted,
#'   presence/absence) or \code{"weighted"} (continuous weights = 1 -
#'   normalised distance).
#' @param threshold Distance threshold for edge inclusion. A single numeric
#'   value (applied to all chains) or a named vector
#'   \code{c(alpha = 0.1, beta = 0.1)} for paired mode.
#' @param method Distance metric passed to \code{immApex::buildNetwork()}.
#'   One of:
#'   \itemize{
#'     \item \code{"normalized_levenshtein"} — Levenshtein normalised by
#'       max sequence length (default). Shorthand that sets
#'       \code{dist_type = "levenshtein"} and \code{normalize = "maxlen"}.
#'     \item \code{"levenshtein"} — Raw Levenshtein edit distance.
#'     \item \code{"hamming"} — Hamming distance (equal-length sequences
#'       only).
#'     \item \code{"damerau"} — Damerau-Levenshtein distance (allows
#'       transpositions).
#'     \item \code{"nw"} — Needleman-Wunsch global alignment score.
#'     \item \code{"sw"} — Smith-Waterman local alignment score.
#'   }
#' @param normalize Normalisation of raw distances:
#'   \code{"none"} (default for raw metrics), \code{"maxlen"} (divide by
#'   \code{max(len1, len2)}), or \code{"length"} (divide by mean length).
#'   Automatically set to \code{"maxlen"} when
#'   \code{method = "normalized_levenshtein"}.
#' @param dist_mat Substitution matrix for alignment-based metrics
#'   (\code{"nw"}, \code{"sw"}). A character name such as
#'   \code{"BLOSUM62"} (default), \code{"BLOSUM45"}, \code{"BLOSUM80"},
#'   \code{"PAM30"}, \code{"PAM250"}, etc., or a custom numeric matrix
#'   with amino acid row/column names. Ignored for edit-distance metrics.
#' @param gap_open Gap opening penalty for alignment metrics
#'   (default \code{-10}). Ignored for edit-distance metrics.
#' @param gap_extend Gap extension penalty for alignment metrics
#'   (default \code{-1}). Ignored for edit-distance metrics.
#' @param self_loops Logical. Include self-loops? Default FALSE.
#' @param verbose Logical. Print progress messages? Default TRUE.
#' @param normalize_v Pass the V gene column through
#'   \code{\link{normalize_v_gene}()} before it is used, so that
#'   \code{TRBV02-01} and \code{TRBV2-1} are one gene. Default FALSE.
#'   Applied once, to the validated data, so the deduplication key, the
#'   V blocking key and the \code{v_gene} vertex attribute all agree. Set
#'   TRUE when the input pools more than one annotation pipeline; leaving it
#'   FALSE on such input silently splits one gene into two V blocks, between
#'   which no edge can ever exist.
#' @param chain_mode Chain mode: \code{"single"} (default, backward
#'   compatible) or \code{"paired"} (dual alpha+beta chain network).
#' @param edge_rule For paired mode: how to combine per-chain edges.
#'   \code{"union"} (edge if either chain similar, default),
#'   \code{"intersection"} (edge only if both chains similar), or
#'   \code{"both"} (same as union, tags which chain(s) contributed).
#' @param dual_alpha Strategy for handling dual-alpha T cells (two alpha
#'   chains per clonotype, semicolon-delimited). \code{"min_distance"}
#'   (default) uses minimum distance across all alpha pairings.
#'   \code{"dominant"} selects the alpha with highest UMI count.
#' @param umi_col Optional column name for alpha UMI counts when
#'   \code{dual_alpha = "dominant"}. Expected to contain semicolon-
#'   delimited values for dual-alpha cells.
#'
#' @return An \code{igraph} object. In single-chain mode: vertex attributes
#'   (\code{name}, \code{cdr3_aa}, \code{v_gene}, \code{count},
#'   \code{seq_length}), edge attributes (\code{distance}, \code{weight}).
#'   In paired mode: vertex attributes include \code{cdr3_aa_alpha},
#'   \code{v_gene_alpha}, \code{cdr3_aa_beta}, \code{v_gene_beta}; edge
#'   attributes include \code{distance_alpha}, \code{distance_beta},
#'   \code{weight}, \code{dominant_chain}.
#'
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, weight_mode = "binary", threshold = 0.15)
#' g
build_network <- function(data,
                          chains = "TRB",
                          group.by = NULL,
                          seq_col = "cdr3_aa",
                          v_col = "v_gene",
                          j_col = "j_gene",
                          id_col = NULL,
                          count_col = NULL,
                          filter_v = TRUE,
                          filter_j = FALSE,
                          block_by = NULL,
                          weight_mode = c("binary", "weighted"),
                          threshold = 0.1,
                          method = c("normalized_levenshtein",
                                     "levenshtein", "hamming",
                                     "damerau", "nw", "sw"),
                          normalize = NULL,
                          dist_mat = NULL,
                          gap_open = -10,
                          gap_extend = -1,
                          self_loops = FALSE,
                          verbose = TRUE,
                          chain_mode = c("single", "paired"),
                          edge_rule = c("union", "intersection", "both"),
                          dual_alpha = c("min_distance", "dominant"),
                          umi_col = NULL,
                          normalize_v = FALSE) {
  weight_mode <- match.arg(weight_mode)
  method <- match.arg(method)
  chain_mode <- match.arg(chain_mode)
  edge_rule <- match.arg(edge_rule)
  dual_alpha <- match.arg(dual_alpha)

  # --- Paired mode: resolve seq_col/v_col to per-chain columns ---
  if (chain_mode == "paired") {
    if (length(seq_col) == 2) {
      seq_col_alpha <- seq_col[1]
      seq_col_beta  <- seq_col[2]
    } else if (length(seq_col) == 1) {
      # Auto-detect: assume default paired column names
      seq_col_alpha <- "cdr3_aa_alpha"
      seq_col_beta  <- "cdr3_aa_beta"
    } else {
      stop("seq_col must be length 1 or 2 for paired mode.", call. = FALSE)
    }
    if (length(v_col) == 2) {
      v_col_alpha <- v_col[1]
      v_col_beta  <- v_col[2]
    } else if (length(v_col) == 1) {
      v_col_alpha <- "v_gene_alpha"
      v_col_beta  <- "v_gene_beta"
    } else {
      stop("v_col must be length 1 or 2 for paired mode.", call. = FALSE)
    }
    # Normalise threshold to named vector
    if (is.null(names(threshold))) {
      threshold <- c(alpha = threshold[1],
                     beta  = if (length(threshold) >= 2) threshold[2]
                             else threshold[1])
    }
    if (!all(c("alpha", "beta") %in% names(threshold))) {
      stop("threshold must be named c(alpha = ..., beta = ...) ",
           "for paired mode.", call. = FALSE)
    }
  }

  # Extract and standardise input from diverse sources
  if (.needs_extraction(data)) {
    if (chain_mode == "paired") {
      # Paired mode: extract both chains and merge by barcode
      paired_chains <- .resolve_paired_chains(chains)
      data <- .extract_paired_input(data, chains = paired_chains,
                                    group.by = group.by)
    } else {
      data <- .extract_input(data, chains = chains, group.by = group.by)
    }
  } else if (is.data.frame(data)) {
    data <- .standardize_colnames(as.data.frame(data))
  } else {
    stop("Unsupported input type: ", paste(class(data), collapse = "/"),
         ". Expected a data.frame, Seurat object, ",
         "SingleCellExperiment object, or combineTCR/combineBCR list.",
         call. = FALSE)
  }

  # Resolve the caller's column names through the same alias table
  # .standardize_colnames() just applied to the data. Without this a valid
  # `v_col = "v"` was rejected by name after its column had been renamed to
  # `v_gene`, and the error named a column the caller did supply.
  seq_col   <- .canonical_col(seq_col, data)
  v_col     <- .canonical_col(v_col, data)
  j_col     <- .canonical_col(j_col, data)
  id_col    <- .canonical_col(id_col, data)
  count_col <- .canonical_col(count_col, data)
  umi_col   <- .canonical_col(umi_col, data)
  if (chain_mode == "paired") {
    seq_col_alpha <- .canonical_col(seq_col_alpha, data)
    seq_col_beta  <- .canonical_col(seq_col_beta, data)
    v_col_alpha   <- .canonical_col(v_col_alpha, data)
    v_col_beta    <- .canonical_col(v_col_beta, data)
  }

  # --- Validation ---
  if (chain_mode == "paired") {
    all_seq_cols <- c(seq_col_alpha, seq_col_beta)
    all_v_cols <- c(v_col_alpha, v_col_beta)
    dt <- validate_input(data, seq_col = all_seq_cols, v_col = all_v_cols,
                          id_col = id_col, count_col = count_col,
                          filter_v = filter_v)
  } else {
    dt <- validate_input(data, seq_col = seq_col, v_col = v_col,
                          id_col = id_col, count_col = count_col,
                          filter_v = filter_v)
  }

  # Validate J-gene column if filtering
  if (filter_j && !j_col %in% names(dt)) {
    stop("Column '", j_col, "' not found in data. ",
         "Set filter_j = FALSE or provide j_col.", call. = FALSE)
  }

  # Normalise the V vocabulary once, here, so the dedup key, the blocking
  # key and the v_gene vertex attribute all agree downstream. Doing it per
  # use would let them disagree.
  if (isTRUE(normalize_v)) {
    for (vc in unique(c(if (chain_mode == "paired") c(v_col_alpha, v_col_beta)
                        else v_col))) {
      if (!is.null(vc) && vc %in% names(dt)) {
        dt[[vc]] <- normalize_v_gene(dt[[vc]])
      }
    }
  }

  n_input <- nrow(dt)

  # ===================================================================
  # PAIRED-CHAIN MODE
  # ===================================================================
  if (chain_mode == "paired") {
    # Deduplicate by both chains
    group_cols <- c(seq_col_alpha, seq_col_beta)
    if (filter_v) group_cols <- c(group_cols, v_col_alpha, v_col_beta)
    if (filter_j) group_cols <- c(group_cols, j_col)

    if (!is.null(count_col)) {
      dt_dedup <- dt[, list(count = sum(get(count_col))), by = group_cols]
    } else {
      dt_dedup <- dt[, list(count = .N), by = group_cols]
    }

    n_seqs <- nrow(dt_dedup)

    if (verbose) {
      message("Building paired-chain network: ", n_seqs,
              " unique clonotype pairs (", n_input, " input rows)")
    }

    # Get per-chain sequences and v genes
    seqs_alpha <- dt_dedup[[seq_col_alpha]]
    seqs_beta  <- dt_dedup[[seq_col_beta]]
    v_alpha <- if (filter_v) dt_dedup[[v_col_alpha]] else NULL
    v_beta  <- if (filter_v) dt_dedup[[v_col_beta]]  else NULL
    umi_alpha_vec <- if (!is.null(umi_col) && umi_col %in% names(dt_dedup)) {
      dt_dedup[[umi_col]]
    } else {
      NULL
    }

    el <- .build_paired_edge_list(
      sequences_alpha = seqs_alpha,
      sequences_beta = seqs_beta,
      v_genes_alpha = v_alpha,
      v_genes_beta = v_beta,
      threshold = threshold,
      edge_rule = edge_rule,
      dual_alpha = dual_alpha,
      umi_alpha = umi_alpha_vec,
      method = method,
      normalize = normalize,
      dist_mat = dist_mat,
      gap_open = gap_open,
      gap_extend = gap_extend,
      filter_v = filter_v,
      filter_j = filter_j,
      weight_mode = weight_mode,
      self_loops = self_loops
    )

    # Build vertex data for paired mode
    vertex_data <- data.table::data.table(
      name = as.character(seq_len(n_seqs)),
      cdr3_aa_alpha = seqs_alpha,
      cdr3_aa_beta = seqs_beta,
      count = dt_dedup[["count"]],
      seq_length_alpha = nchar(gsub(";.*", "", seqs_alpha)),
      seq_length_beta = nchar(seqs_beta)
    )
    if (filter_v) {
      vertex_data[["v_gene_alpha"]] <- dt_dedup[[v_col_alpha]]
      vertex_data[["v_gene_beta"]]  <- dt_dedup[[v_col_beta]]
    }
    if (filter_j) {
      vertex_data[["j_gene"]] <- dt_dedup[[j_col]]
    }
    # Record the explicit blocking so summarize_network() can read it. A list
    # of passes has no single per-node block, so only a single vector is
    # recorded; the union of overlapping passes is not a partition.
    if (!is.null(block_by) && !is.list(block_by)) {
      vertex_data[["block"]] <- as.character(block_by)
    }

    # Set IDs
    if (!is.null(id_col)) {
      id_map <- dt[, list(id = get(id_col)[1]), by = group_cols]
      vertex_data[["name"]] <- as.character(id_map[["id"]])
    }

    g <- as_network(el, vertex_data = vertex_data, weight_mode = weight_mode)

    # Graph attributes
    g <- igraph::set_graph_attr(g, "weight_mode", weight_mode)
    g <- igraph::set_graph_attr(g, "threshold_alpha", threshold[["alpha"]])
    g <- igraph::set_graph_attr(g, "threshold_beta", threshold[["beta"]])
    g <- igraph::set_graph_attr(g, "threshold", threshold)
    g <- igraph::set_graph_attr(g, "method", method)
    g <- igraph::set_graph_attr(g, "n_input_sequences", n_input)
    g <- igraph::set_graph_attr(g, "filter_v", filter_v)
    g <- igraph::set_graph_attr(g, "v_normalized", isTRUE(normalize_v))
    g <- igraph::set_graph_attr(g, "filter_j", filter_j)
    g <- igraph::set_graph_attr(g, "chain_mode", "paired")
    g <- igraph::set_graph_attr(g, "edge_rule", edge_rule)
    g <- igraph::set_graph_attr(g, "dual_alpha", dual_alpha)
    g <- igraph::set_graph_attr(g, "build_date", as.character(Sys.Date()))
    g <- igraph::set_graph_attr(g, "immNephila_version",
                                 as.character(packageVersion("immNephila")))

  } else {
    # ===================================================================
    # SINGLE-CHAIN MODE (existing behaviour, unchanged)
    # ===================================================================

    # Deduplicate: collapse identical seq + v_gene (+ j_gene), sum counts
    group_cols <- seq_col
    if (filter_v) group_cols <- c(group_cols, v_col)
    if (filter_j) group_cols <- c(group_cols, j_col)

    if (!is.null(count_col)) {
      dt_dedup <- dt[, list(count = sum(get(count_col))), by = group_cols]
    } else {
      dt_dedup <- dt[, list(count = .N), by = group_cols]
    }

    seqs <- dt_dedup[[seq_col]]
    n_seqs <- length(seqs)

    # Hamming requires equal length
    if (method == "hamming") {
      lens <- nchar(seqs)
      if (length(unique(lens)) > 1) {
        stop("method = 'hamming' requires all sequences to have equal ",
             "length. Found lengths: ",
             paste(sort(unique(lens)), collapse = ", "), call. = FALSE)
      }
    }

    if (verbose) {
      message("Building network: ", n_seqs, " unique sequences ",
              "(", n_input, " input rows)")
    }

    # Build edge list
    v_genes_vec <- if (filter_v) dt_dedup[[v_col]] else NULL
    j_genes_vec <- if (filter_j) dt_dedup[[j_col]] else NULL

    el <- build_edge_list(
      sequences = seqs,
      v_genes = v_genes_vec,
      j_genes = j_genes_vec,
      filter_v = filter_v,
      filter_j = filter_j,
      block_by = block_by,
      threshold = threshold,
      method = method,
      normalize = normalize,
      dist_mat = dist_mat,
      gap_open = gap_open,
      gap_extend = gap_extend,
      weight_mode = weight_mode,
      self_loops = self_loops
    )

    # Construct vertex data
    vertex_data <- data.table::data.table(
      name = as.character(seq_len(n_seqs)),
      cdr3_aa = seqs,
      count = dt_dedup[["count"]],
      seq_length = nchar(seqs)
    )
    if (filter_v) {
      vertex_data[["v_gene"]] <- dt_dedup[[v_col]]
    }
    if (filter_j) {
      vertex_data[["j_gene"]] <- dt_dedup[[j_col]]
    }
    # Record the explicit blocking so summarize_network() can read it. A list
    # of passes has no single per-node block, so only a single vector is
    # recorded; the union of overlapping passes is not a partition.
    if (!is.null(block_by) && !is.list(block_by)) {
      vertex_data[["block"]] <- as.character(block_by)
    }

    # Set IDs
    if (!is.null(id_col)) {
      # use first id for each deduplicated sequence
      id_map <- dt[, list(id = get(id_col)[1]), by = group_cols]
      vertex_data[["name"]] <- as.character(id_map[["id"]])
    }

    g <- as_network(el, vertex_data = vertex_data, weight_mode = weight_mode)

    # Set graph attributes
    g <- igraph::set_graph_attr(g, "weight_mode", weight_mode)
    g <- igraph::set_graph_attr(g, "threshold", threshold)
    g <- igraph::set_graph_attr(g, "method", method)
    g <- igraph::set_graph_attr(g, "n_input_sequences", n_input)
    g <- igraph::set_graph_attr(g, "filter_v", filter_v)
    g <- igraph::set_graph_attr(g, "v_normalized", isTRUE(normalize_v))
    g <- igraph::set_graph_attr(g, "filter_j", filter_j)
    g <- igraph::set_graph_attr(g, "chain_mode", "single")
    g <- igraph::set_graph_attr(g, "build_date", as.character(Sys.Date()))
    g <- igraph::set_graph_attr(g, "immNephila_version",
                                 as.character(packageVersion("immNephila")))
  }

  # Record the facts unconditionally, warn only when the caller is listening.
  # These fired once per build, so a 96-rung subsampling ladder collapsed
  # into "There were 50 or more warnings" and hid everything. A ladder can
  # now read graph_attr(g, "singleton_fraction") per rung and aggregate.
  n_edges <- igraph::ecount(g)
  n_singletons <- sum(igraph::degree(g) == 0)
  g <- igraph::set_graph_attr(g, "n_singletons", n_singletons)
  g <- igraph::set_graph_attr(g, "singleton_fraction",
                              if (n_seqs > 0) n_singletons / n_seqs else NA_real_)
  if (verbose && n_singletons > n_seqs * 0.5) {
    warning(round(n_singletons / n_seqs * 100, 1),
            "% of sequences are singletons (no edges). ",
            "Consider increasing threshold.", call. = FALSE)
  }
  if (verbose && n_edges > 1e6) {
    warning("Network has ", n_edges, " edges (>1M). ",
            "Consider decreasing threshold.", call. = FALSE)
  }

  if (verbose) {
    message("Network: ", igraph::vcount(g), " nodes, ",
            n_edges, " edges")
  }
  g
}


#' Coerce edge endpoints to 1-based integer indices into `sequences`
#'
#' `build_edge_list()` has two backends and two paths. The V-blocked path
#' remaps local indices through `idx[]` and so returns integers, while the
#' ungrouped path passes immApex's output straight through, and immApex emits
#' the same 1-based indices stored as character. That split had two
#' consequences: `pmin()`/`pmax()` on character endpoints ordered
#' lexicographically ("10" below "9"), and `nchar(sequences[from])` with a
#' character `from` was a name lookup into an unnamed vector, which returned
#' NA and made every weight NA on the non-normalised weighted path.
#'
#' @param x Endpoint column, integer, numeric or character.
#' @param sequences The sequence vector the indices point into.
#' @return An integer vector of indices.
#' @noRd
.to_node_index <- function(x, sequences) {
  if (is.integer(x)) return(x)
  if (is.numeric(x)) return(as.integer(x))
  i <- suppressWarnings(as.integer(as.character(x)))
  if (!anyNA(i) && all(i >= 1L & i <= length(sequences))) return(i)
  m <- match(as.character(x), sequences)
  if (anyNA(m)) {
    stop("Edge endpoints from the distance backend are neither 1-based ",
         "indices into `sequences` nor sequences present in it.",
         call. = FALSE)
  }
  m
}


#' The empty edge list, in the documented schema
#'
#' Factored out so the two empty return points cannot drift from each other
#' or from the populated return.
#' @noRd
.empty_edge_list <- function(return_distances, with_v) {
  dt <- data.table::data.table(
    from = integer(0), to = integer(0),
    distance = numeric(0), weight = numeric(0)
  )
  if (with_v) dt[, "v_gene" := character(0)]
  if (!return_distances) dt[, "distance" := NULL]
  dt[]
}


#' Build an edge list from sequences
#'
#' Lower-level function that computes pairwise distances and returns an
#' edge list without constructing the igraph object. Supports all distance
#' metrics available in \code{immApex::buildNetwork()}.
#'
#' @param sequences Character vector of CDR3 amino acid sequences.
#' @param v_genes Character vector of V gene annotations (same length as
#'   sequences). NULL if not using V-gene filtering.
#' @param j_genes Character vector of J gene annotations (same length as
#'   sequences). NULL if not using J-gene filtering.
#' @param filter_v Logical. If TRUE and v_genes provided, only compute
#'   distances within V-gene groups.
#' @param filter_j Logical. If TRUE and j_genes provided, only compute
#'   distances within J-gene groups.
#' @param block_by Optional explicit blocking, replacing the V/J key. A vector
#'   of length `length(sequences)` compares only sequences sharing a value. A
#'   list of such vectors runs one pass per element and unions the edge sets,
#'   which is how an overlapping grouping is expressed, since one vector cannot
#'   place a sequence in two blocks. The labelling column is then `block`
#'   rather than `v_gene`.
#'
#'   Blocking changes what an edge means, so it is not only a speed knob.
#'   Blocking on exact CDR3 length with `normalized_levenshtein` admits
#'   substitutions and excludes every insertion and deletion. Measured: exact
#'   length gives a 0.2438 component ceiling for 4.7x the comparisons, and a
#'   length band reaches full recovery only at 64% of the unblocked cost. The
#'   cheap keys do not buy connectivity.
#'
#'   A band admitting one insertion or deletion is
#'   `list(len %/% 2L, (len + 1L) %/% 2L)`, which covers every pair whose
#'   lengths differ by at most 1 and no pair beyond it. Two passes on `len` and
#'   `len - 1L` would not: a constant shift gives the same partition twice.
#' @param threshold Distance threshold for edge inclusion.
#' @param method Distance metric. See [build_network()] for options.
#' @param normalize Normalisation strategy: \code{"none"} (default),
#'   \code{"maxlen"}, or \code{"length"}. Automatically set for
#'   \code{method = "normalized_levenshtein"}.
#' @param dist_mat Substitution matrix for NW/SW (e.g. \code{"BLOSUM62"}).
#' @param gap_open Gap opening penalty for alignment metrics.
#' @param gap_extend Gap extension penalty for alignment metrics.
#' @param weight_mode Edge weighting: \code{"binary"} or \code{"weighted"}.
#' @param self_loops Logical. Include self-loops? Default FALSE.
#' @param return_distances Logical. Include raw distance column?
#'   Default TRUE.
#' @param normalize_v Pass \code{v_genes} through
#'   \code{\link{normalize_v_gene}()} before it is used as a blocking key.
#'   Default FALSE. Set TRUE when the V gene names come from more than one
#'   annotation pipeline, so that \code{TRBV02-01} and \code{TRBV2-1} block
#'   together instead of forming two blocks that can never share an edge.
#'
#' @return A data.table with, in order: \code{from} and \code{to}, both
#'   \strong{integer} 1-based indices into \code{sequences} and always
#'   \code{from < to}; \code{distance} (if \code{return_distances});
#'   \code{weight}; and \code{v_gene} only when V blocking actually happened,
#'   that is when \code{filter_v} is TRUE \emph{and} \code{v_genes} is
#'   non-NULL. The schema is the same on every return path, including the
#'   empty ones, and does not depend on which distance backend ran. Before
#'   0.99.4 the ungrouped path returned character endpoints and no
#'   \code{v_gene} column.
#'
#' @export
#'
#' @examples
#' seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY")
#' build_edge_list(seqs, threshold = 0.3, method = "normalized_levenshtein")
build_edge_list <- function(sequences,
                            v_genes = NULL,
                            j_genes = NULL,
                            filter_v = TRUE,
                            filter_j = FALSE,
                            block_by = NULL,
                            threshold = 0.1,
                            method = c("normalized_levenshtein",
                                       "levenshtein", "hamming",
                                       "damerau", "nw", "sw"),
                            normalize = NULL,
                            dist_mat = NULL,
                            gap_open = -10,
                            gap_extend = -1,
                            weight_mode = c("binary", "weighted"),
                            self_loops = FALSE,
                            return_distances = TRUE,
                            normalize_v = FALSE) {
  method <- match.arg(method)
  weight_mode <- match.arg(weight_mode)
  n <- length(sequences)

  # Normalise the blocking vocabulary before it becomes a key, so a
  # zero-padded and an IMGT-style name land in the same block.
  if (isTRUE(normalize_v) && !is.null(v_genes)) {
    v_genes <- normalize_v_gene(v_genes)
  }

  if (n == 0) {
    return(.empty_edge_list(return_distances,
                            with_v = filter_v && !is.null(v_genes)))
  }

  # The aligners need a SIMILARITY matrix. Passing a distance matrix returns
  # every pair at distance exactly 0, with no warning, which is
  # indistinguishable from a perfectly similar cohort. A substitution matrix
  # scores a residue highest against itself, so the diagonal is the row
  # maximum; a distance matrix has a zero diagonal, which is the row minimum.
  if (method %in% c("nw", "sw") &&
      (is.matrix(dist_mat) || inherits(dist_mat, "Matrix"))) {
    dm_chk <- as.matrix(dist_mat)
    if (nrow(dm_chk) != ncol(dm_chk)) {
      stop("`dist_mat` must be square; got ", nrow(dm_chk), " x ",
           ncol(dm_chk), ".", call. = FALSE)
    }
    d_diag <- diag(dm_chk)
    row_max <- apply(dm_chk, 1, max, na.rm = TRUE)
    bad <- sum(d_diag < row_max, na.rm = TRUE)
    if (!length(d_diag) || anyNA(d_diag) || bad > 0) {
      stop("`dist_mat` for method = \"", method, "\" must be a similarity ",
           "matrix, such as BLOSUM62, where each diagonal entry is the ",
           "largest in its row. The matrix supplied has ", bad,
           " row(s) whose diagonal is not the row maximum, which is what a ",
           "distance matrix looks like. Passing a distance matrix returns ",
           "every pair at distance exactly 0, with no warning.",
           call. = FALSE)
    }
    if (is.null(rownames(dm_chk)) || is.null(colnames(dm_chk))) {
      stop("`dist_mat` needs amino acid row and column names.",
           call. = FALSE)
    }
  }

  # Resolve immApex parameters from method shorthand
  resolved <- .resolve_immapex_params(method, normalize)
  immapex_dist_type <- resolved$dist_type
  immapex_normalize <- resolved$normalize

  # One pass per blocking key. `block_by` replaces the V/J key when supplied;
  # a list of vectors runs one pass per element and unions the edge sets,
  # which is how an overlapping grouping such as a length band is expressed,
  # since one grouping vector cannot put a sequence in two blocks.
  block_keys <- NULL
  if (!is.null(block_by)) {
    bl <- if (is.list(block_by)) block_by else list(block_by)
    for (i in seq_along(bl)) {
      if (length(bl[[i]]) != n) {
        stop("`block_by` must have one entry per sequence (", n, "); ",
             "element ", i, " has ", length(bl[[i]]), ".", call. = FALSE)
      }
    }
    block_keys <- lapply(bl, as.character)
  } else if ((filter_v && !is.null(v_genes)) ||
             (filter_j && !is.null(j_genes))) {
    group_key <- rep("all", n)
    if (filter_v && !is.null(v_genes)) {
      group_key <- paste0(group_key, "_", v_genes)
    }
    if (filter_j && !is.null(j_genes)) {
      group_key <- paste0(group_key, "_", j_genes)
    }
    block_keys <- list(group_key)
  }

  if (!is.null(block_keys)) {
    edge_parts <- unlist(lapply(block_keys, function(group_key) {
    groups <- split(seq_len(n), group_key)
    lapply(names(groups), function(gk) {
      idx <- groups[[gk]]
      if (length(idx) < 2) return(NULL)
      sub_seqs <- sequences[idx]

      el <- .compute_edges_immapex(
        sub_seqs, threshold,
        dist_type = immapex_dist_type,
        normalize = immapex_normalize,
        dist_mat = dist_mat,
        gap_open = gap_open,
        gap_extend = gap_extend,
        method = method
      )

      if (is.null(el) || nrow(el) == 0) return(NULL)

      # Map local indices back to global
      el$from <- idx[as.integer(el$from)]
      el$to <- idx[as.integer(el$to)]
      if (is.null(block_by) && filter_v && !is.null(v_genes)) {
        el$v_gene <- v_genes[idx[1]]
      } else if (!is.null(block_by)) {
        el$block <- gk
      }
      el
    })
    }), recursive = FALSE)
    edges <- data.table::rbindlist(edge_parts, fill = TRUE)
  } else {
    edges <- .compute_edges_immapex(
      sequences, threshold,
      dist_type = immapex_dist_type,
      normalize = immapex_normalize,
      dist_mat = dist_mat,
      gap_open = gap_open,
      gap_extend = gap_extend,
      method = method
    )
    if (!is.null(edges) && nrow(edges) > 0) {
      edges <- data.table::as.data.table(edges)
    }
  }

  if (is.null(edges) || nrow(edges) == 0) {
    return(.empty_edge_list(return_distances,
                            with_v = filter_v && !is.null(v_genes)))
  }

  edges <- data.table::as.data.table(edges)

  # One endpoint type, before anything reads the endpoints. The canonical
  # from < to swap below and the weight block further down both depend on
  # these being integers.
  edges[, "from" := .to_node_index(from, sequences)]
  edges[, "to" := .to_node_index(to, sequences)]

  # Remove self-loops if not wanted
  if (!self_loops) {
    edges <- edges[edges$from != edges$to]
  }

  # Ensure from < to (canonical ordering, no duplicates)
  swap <- edges$from > edges$to
  if (any(swap)) {
    tmp <- edges$from[swap]
    edges$from[swap] <- edges$to[swap]
    edges$to[swap] <- tmp
  }
  edges <- unique(edges, by = c("from", "to"))

  # Compute weights
  if (weight_mode == "binary") {
    edges$weight <- 1
  } else {
    # weighted: 1 - normalized_distance
    if (immapex_normalize != "none") {
      # Distances are already normalised to [0, 1]
      edges$weight <- 1 - edges$distance
    } else {
      # Raw distances; normalise by max sequence length in pair
      len_from <- nchar(sequences[edges$from])
      len_to <- nchar(sequences[edges$to])
      max_len <- pmax(len_from, len_to)
      max_len[max_len == 0] <- 1
      edges$weight <- 1 - edges$distance / max_len
    }
    edges$weight <- pmax(edges$weight, 0)
  }

  if (!return_distances) {
    edges[, distance := NULL]
  }

  edges
}


#' Build paired-chain edge list
#'
#' Computes edges for paired (alpha, beta) chain mode. Calls
#' \code{build_edge_list()} independently for each chain, then merges
#' results according to the specified edge rule.
#'
#' @param sequences_alpha Character vector of CDR3 alpha sequences.
#' @param sequences_beta Character vector of CDR3 beta sequences.
#' @param v_genes_alpha Character vector of V gene alpha annotations (or NULL).
#' @param v_genes_beta Character vector of V gene beta annotations (or NULL).
#' @param threshold Named numeric vector with elements \code{alpha} and
#'   \code{beta}.
#' @param edge_rule One of \code{"union"}, \code{"intersection"}, or
#'   \code{"both"}.
#' @param dual_alpha Strategy for dual-alpha chains: \code{"min_distance"}
#'   or \code{"dominant"}.
#' @param umi_alpha Optional numeric vector of alpha UMI counts (for
#'   \code{dual_alpha = "dominant"}).
#' @param method Distance metric.
#' @param normalize Normalisation strategy.
#' @param dist_mat Substitution matrix.
#' @param gap_open Gap opening penalty.
#' @param gap_extend Gap extension penalty.
#' @param filter_v Logical.
#' @param filter_j Logical.
#' @param j_genes_alpha J gene alpha vector (or NULL).
#' @param j_genes_beta J gene beta vector (or NULL).
#' @param weight_mode \code{"binary"} or \code{"weighted"}.
#' @param self_loops Logical.
#'
#' @return A data.table with columns: \code{from}, \code{to},
#'   \code{distance_alpha}, \code{distance_beta}, \code{weight},
#'   \code{dominant_chain}.
#' @noRd
.build_paired_edge_list <- function(sequences_alpha,
                                     sequences_beta,
                                     v_genes_alpha = NULL,
                                     v_genes_beta = NULL,
                                     threshold = c(alpha = 0.1, beta = 0.1),
                                     edge_rule = "union",
                                     dual_alpha = "min_distance",
                                     umi_alpha = NULL,
                                     method = "normalized_levenshtein",
                                     normalize = NULL,
                                     dist_mat = NULL,
                                     gap_open = -10,
                                     gap_extend = -1,
                                     filter_v = TRUE,
                                     filter_j = FALSE,
                                     j_genes_alpha = NULL,
                                     j_genes_beta = NULL,
                                     weight_mode = "weighted",
                                     self_loops = FALSE) {

  tau_alpha <- threshold[["alpha"]]
  tau_beta  <- threshold[["beta"]]

  # --- Handle dual-alpha pre-processing ---
  # Dual-alpha sequences contain semicolons (e.g., "CAVDAGN;CAGTSSG")
  has_dual <- grepl(";", sequences_alpha, fixed = TRUE)

  if (any(has_dual) && dual_alpha == "dominant") {
    # Select alpha chain with highest UMI; fallback to first if no UMI
    sequences_alpha <- vapply(seq_along(sequences_alpha), function(i) {
      if (!has_dual[i]) return(sequences_alpha[i])
      parts <- strsplit(sequences_alpha[i], ";", fixed = TRUE)[[1]]
      if (!is.null(umi_alpha)) {
        umi_parts <- as.numeric(strsplit(as.character(umi_alpha[i]),
                                         ";", fixed = TRUE)[[1]])
        parts[which.max(umi_parts)]
      } else {
        parts[1]
      }
    }, character(1))
    has_dual <- rep(FALSE, length(sequences_alpha))
    # Also resolve dual v_genes if present
    if (!is.null(v_genes_alpha)) {
      v_genes_alpha <- vapply(seq_along(v_genes_alpha), function(i) {
        if (!grepl(";", v_genes_alpha[i], fixed = TRUE)) {
          return(v_genes_alpha[i])
        }
        strsplit(v_genes_alpha[i], ";", fixed = TRUE)[[1]][1]
      }, character(1))
    }
  }

  # --- Compute beta edges ---
  el_beta <- build_edge_list(
    sequences = sequences_beta,
    v_genes = v_genes_beta,
    j_genes = j_genes_beta,
    filter_v = filter_v,
    filter_j = filter_j,
    threshold = tau_beta,
    method = method,
    normalize = normalize,
    dist_mat = dist_mat,
    gap_open = gap_open,
    gap_extend = gap_extend,
    weight_mode = "weighted",
    self_loops = self_loops,
    return_distances = TRUE
  )

  # --- Compute alpha edges ---
  if (any(has_dual) && dual_alpha == "min_distance") {
    el_alpha <- .build_dual_alpha_edge_list(
      sequences_alpha = sequences_alpha,
      v_genes_alpha = v_genes_alpha,
      tau_alpha = tau_alpha,
      method = method,
      normalize = normalize,
      dist_mat = dist_mat,
      gap_open = gap_open,
      gap_extend = gap_extend,
      filter_v = filter_v,
      self_loops = self_loops
    )
  } else {
    el_alpha <- build_edge_list(
      sequences = sequences_alpha,
      v_genes = v_genes_alpha,
      j_genes = j_genes_alpha,
      filter_v = filter_v,
      filter_j = filter_j,
      threshold = tau_alpha,
      method = method,
      normalize = normalize,
      dist_mat = dist_mat,
      gap_open = gap_open,
      gap_extend = gap_extend,
      weight_mode = "weighted",
      self_loops = self_loops,
      return_distances = TRUE
    )
  }

  # --- Rename distance columns ---
  if (nrow(el_beta) > 0) {
    data.table::setnames(el_beta, "distance", "distance_beta")
    data.table::setnames(el_beta, "weight", "weight_beta")
    # Drop v_gene column if present to avoid merge conflict
    if ("v_gene" %in% names(el_beta)) el_beta[, v_gene := NULL]
  } else {
    el_beta <- data.table::data.table(
      from = integer(0), to = integer(0),
      distance_beta = numeric(0), weight_beta = numeric(0)
    )
  }

  if (nrow(el_alpha) > 0) {
    data.table::setnames(el_alpha, "distance", "distance_alpha")
    data.table::setnames(el_alpha, "weight", "weight_alpha")
    if ("v_gene" %in% names(el_alpha)) el_alpha[, v_gene := NULL]
  } else {
    el_alpha <- data.table::data.table(
      from = integer(0), to = integer(0),
      distance_alpha = numeric(0), weight_alpha = numeric(0)
    )
  }

  # --- Merge by edge rule ---
  if (edge_rule == "union") {
    edges <- merge(el_alpha, el_beta, by = c("from", "to"), all = TRUE)
  } else if (edge_rule == "intersection") {
    edges <- merge(el_alpha, el_beta, by = c("from", "to"), all = FALSE)
  } else {
    # "both": same as union but tag which chain(s) contributed
    edges <- merge(el_alpha, el_beta, by = c("from", "to"), all = TRUE)
  }

  if (nrow(edges) == 0) {
    return(data.table::data.table(
      from = integer(0), to = integer(0),
      distance_alpha = numeric(0), distance_beta = numeric(0),
      weight = numeric(0), dominant_chain = character(0)
    ))
  }

  # Fill NAs from the outer join
  edges[is.na(distance_alpha), distance_alpha := Inf]
  edges[is.na(distance_beta), distance_beta := Inf]
  edges[is.na(weight_alpha), weight_alpha := 0]
  edges[is.na(weight_beta), weight_beta := 0]

  # --- Compute combined similarity and weight ---
  # sim = max(0, 1 - d/tau) for each chain
  sim_alpha <- pmax(0, 1 - edges$distance_alpha / tau_alpha)
  sim_beta  <- pmax(0, 1 - edges$distance_beta / tau_beta)
  # Handle Inf distances -> sim = 0

  sim_alpha[!is.finite(edges$distance_alpha)] <- 0
  sim_beta[!is.finite(edges$distance_beta)] <- 0

  if (weight_mode == "binary") {
    edges$weight <- 1
  } else {
    edges$weight <- pmax(sim_alpha, sim_beta)
  }

  # Dominant chain
  edges$dominant_chain <- ifelse(sim_alpha > sim_beta, "alpha", "beta")
  # When tied, default to beta
  edges$dominant_chain[sim_alpha == sim_beta] <- "beta"

  # Replace Inf distances with NA for cleaner output
  edges[is.infinite(distance_alpha), distance_alpha := NA_real_]
  edges[is.infinite(distance_beta), distance_beta := NA_real_]

  # Drop intermediate weight columns
  edges[, c("weight_alpha", "weight_beta") := NULL]

  edges
}


#' Build edge list for dual-alpha sequences using min-distance
#'
#' For clonotypes with two alpha chains, compute the minimum distance
#' across all alpha-chain pairings.
#'
#' @noRd
.build_dual_alpha_edge_list <- function(sequences_alpha,
                                         v_genes_alpha = NULL,
                                         tau_alpha = 0.1,
                                         method = "normalized_levenshtein",
                                         normalize = NULL,
                                         dist_mat = NULL,
                                         gap_open = -10,
                                         gap_extend = -1,
                                         filter_v = TRUE,
                                         self_loops = FALSE) {
  n <- length(sequences_alpha)

  # Split dual-alpha sequences; single-alpha get one element

  alpha_parts <- strsplit(sequences_alpha, ";", fixed = TRUE)
  v_parts <- if (!is.null(v_genes_alpha)) {
    strsplit(v_genes_alpha, ";", fixed = TRUE)
  } else {
    NULL
  }

  # Expand: create all unique alpha chains with mapping back to clonotype.
  # Vectorized over the already-split list (no per-element vector growth).
  lens <- lengths(alpha_parts)
  expanded_seqs <- unlist(alpha_parts, use.names = FALSE)
  expanded_idx <- rep.int(seq_len(n), lens)
  expanded_chain <- sequence(lens)
  expanded_v <- if (!is.null(v_parts)) {
    # Recycle the first V gene when a clonotype lists fewer V genes than chains.
    unlist(Map(function(parts, vp) {
      k <- seq_along(parts)
      ifelse(k <= length(vp), vp[pmin(k, length(vp))], vp[1])
    }, alpha_parts, v_parts), use.names = FALSE)
  } else {
    character(0)
  }

  # Compute edge list on expanded sequences
  el_exp <- build_edge_list(
    sequences = expanded_seqs,
    v_genes = if (filter_v && length(expanded_v) > 0) expanded_v else NULL,
    filter_v = filter_v && length(expanded_v) > 0,
    threshold = tau_alpha,
    method = method,
    normalize = normalize,
    dist_mat = dist_mat,
    gap_open = gap_open,
    gap_extend = gap_extend,
    weight_mode = "weighted",
    self_loops = self_loops,
    return_distances = TRUE
  )

  if (nrow(el_exp) == 0) {
    return(data.table::data.table(
      from = integer(0), to = integer(0),
      distance = numeric(0), weight = numeric(0)
    ))
  }

  # Map expanded indices back to clonotype indices
  el_exp$clono_from <- expanded_idx[el_exp$from]
  el_exp$clono_to <- expanded_idx[el_exp$to]

  # Remove self-clonotype edges
  el_exp <- el_exp[el_exp$clono_from != el_exp$clono_to, ]
  if (nrow(el_exp) == 0) {
    return(data.table::data.table(
      from = integer(0), to = integer(0),
      distance = numeric(0), weight = numeric(0)
    ))
  }

  # Canonical ordering
  swap <- el_exp$clono_from > el_exp$clono_to
  if (any(swap)) {
    tmp <- el_exp$clono_from[swap]
    el_exp$clono_from[swap] <- el_exp$clono_to[swap]
    el_exp$clono_to[swap] <- tmp
  }

  # Take minimum distance per clonotype pair
  el_exp <- data.table::as.data.table(el_exp)
  result <- el_exp[, list(distance = min(distance)), by = list(
    from = clono_from, to = clono_to
  )]
  result$weight <- 1 - result$distance
  result$weight <- pmax(result$weight, 0)

  result
}


#' Resolve immApex parameters from method shorthand
#'
#' Maps the user-facing \code{method} name to the \code{dist_type} and
#' \code{normalize} parameters expected by \code{immApex::buildNetwork()}.
#'
#' @param method User-facing method name.
#' @param normalize User-specified normalisation (NULL = auto).
#' @return Named list with \code{dist_type} and \code{normalize}.
#' @noRd
.resolve_immapex_params <- function(method, normalize = NULL) {
  if (method == "normalized_levenshtein") {
    dist_type <- "levenshtein"
    norm <- normalize %||% "maxlen"
  } else if (method %in% c("levenshtein", "hamming", "damerau")) {
    dist_type <- method
    norm <- normalize %||% "none"
  } else if (method %in% c("nw", "sw")) {
    dist_type <- method
    norm <- normalize %||% "maxlen"
  } else {
    stop("Unknown method: ", method, call. = FALSE)
  }
  list(dist_type = dist_type, normalize = norm)
}


#' Compute edges using immApex backend
#'
#' Calls \code{immApex::buildNetwork()} to compute pairwise distances
#' and returns edges within the specified distance threshold.
#' immApex versions may interpret the threshold parameter differently,
#' so we always re-filter the returned edges ourselves to guarantee
#' \code{distance <= threshold}.
#'
#' @param seqs Character vector of sequences.
#' @param threshold Numeric distance threshold.
#' @param dist_type immApex dist_type parameter.
#' @param normalize immApex normalize parameter.
#' @param dist_mat Substitution matrix name or matrix object.
#' @param gap_open Gap opening penalty.
#' @param gap_extend Gap extension penalty.
#' @param method Original user-facing method name (for fallback logic).
#' @return data.table with from, to, distance columns or NULL.
#' @noRd
.compute_edges_immapex <- function(seqs, threshold,
                                   dist_type = "levenshtein",
                                   normalize = "none",
                                   dist_mat = NULL,
                                   gap_open = -10,
                                   gap_extend = -1,
                                   method = "normalized_levenshtein") {
  n <- length(seqs)
  if (n < 2) return(NULL)

  # Build the call arguments
  call_args <- list(
    input.sequences = seqs,
    threshold = threshold,
    dist_type = dist_type,
    normalize = normalize,
    output = "edges",
    weight = "dist"
  )

  # Add alignment-specific parameters
  if (dist_type %in% c("nw", "sw")) {
    if (!is.null(dist_mat)) call_args$dist_mat <- dist_mat
    call_args$gap_open <- gap_open
    call_args$gap_extend <- gap_extend
  }

  el <- tryCatch(
    do.call(immApex::buildNetwork, call_args),
    error = function(e) {
      # Fallback to stringdist for edit-distance metrics only
      if (method %in% c("normalized_levenshtein", "levenshtein",
                         "hamming", "damerau")) {
        # The stringdist fallback builds a dense n x n distance matrix. That
        # is fine for a small block and hopeless for a large one, so refuse
        # instead of quietly starting an all-pairs computation.
        limit <- getOption("immNephila.max_stringdist_block", 5000)
        if (n > limit) {
          stop("immApex::buildNetwork() failed on a block of ",
               format(n, big.mark = ","), " sequences: ", conditionMessage(e),
               ". The stringdist fallback is all-pairs (",
               format(signif(8 * n^2 / 2^30, 3)), " GB here) and is only ",
               "used for blocks of up to ", limit, " sequences. Fix the ",
               "immApex error, or raise ",
               "options(immNephila.max_stringdist_block = ).", call. = FALSE)
        }
        .compute_edges_stringdist(seqs, threshold, method)
      } else {
        stop("immApex::buildNetwork() failed for method '",
             method, "': ", conditionMessage(e), call. = FALSE)
      }
    }
  )

  if (is.null(el) || nrow(el) == 0) return(NULL)

  # Standardize column names
  names(el)[names(el) == "dist"] <- "distance"
  if (!"distance" %in% names(el) && "weight" %in% names(el)) {
    names(el)[names(el) == "weight"] <- "distance"
  }
  el <- data.table::as.data.table(el)

  # Ensure distances are normalised when they should be
  if (normalize != "none" && "distance" %in% names(el)) {
    max_dist <- max(el$distance, na.rm = TRUE)
    if (max_dist > 1) {
      # Distances are raw counts; normalise by max sequence length
      len_from <- nchar(seqs[as.integer(el$from)])
      len_to   <- nchar(seqs[as.integer(el$to)])
      max_len  <- pmax(len_from, len_to)
      max_len[max_len == 0] <- 1
      el$distance <- el$distance / max_len
    }
  }

  # Enforce distance <= threshold regardless of how immApex filtered
  if ("distance" %in% names(el)) {
    el <- el[el$distance <= threshold]
  }

  if (nrow(el) == 0) return(NULL)
  el
}


#' Fallback edge computation using stringdist
#' @noRd
.compute_edges_stringdist <- function(seqs, threshold, method) {
  sd_method <- switch(method,
    normalized_levenshtein = "lv",
    levenshtein = "lv",
    hamming = "hamming",
    damerau = "dl",
    "lv"
  )

  dm <- stringdist::stringdistmatrix(seqs, seqs, method = sd_method)

  if (method == "normalized_levenshtein") {
    len_mat <- outer(nchar(seqs), nchar(seqs), pmax)
    len_mat[len_mat == 0] <- 1
    dm <- dm / len_mat
  }

  # Find pairs within threshold
  idx <- which(dm <= threshold & upper.tri(dm), arr.ind = TRUE)
  if (nrow(idx) == 0) return(NULL)

  data.table::data.table(
    from = idx[, 1],
    to = idx[, 2],
    distance = dm[idx]
  )
}


#' Convert an edge list to an igraph object
#'
#' @param edge_list A data.frame or data.table with at least \code{from}
#'   and \code{to} columns (integer indices or character names).
#' @param vertex_data Optional data.frame of vertex attributes. Must
#'   contain a \code{name} column.
#' @param weight_mode Edge weighting mode (\code{"binary"} or
#'   \code{"weighted"}).
#' @param directed Logical. Create a directed graph? Default FALSE.
#'
#' @return An undirected igraph object.
#' @export
#'
#' @examples
#' el <- data.frame(from = c("A", "B"), to = c("B", "C"), weight = c(1, 1))
#' g <- as_network(el)
as_network <- function(edge_list,
                       vertex_data = NULL,
                       weight_mode = c("binary", "weighted"),
                       directed = FALSE) {
  weight_mode <- match.arg(weight_mode)

  if (is.null(edge_list) || nrow(edge_list) == 0) {
    if (!is.null(vertex_data)) {
      g <- igraph::make_empty_graph(
        n = nrow(vertex_data), directed = directed
      )
      igraph::V(g)$name <- as.character(vertex_data$name)
      for (col in setdiff(names(vertex_data), "name")) {
        g <- igraph::set_vertex_attr(
          g, col, value = vertex_data[[col]]
        )
      }
    } else {
      g <- igraph::make_empty_graph(directed = directed)
    }
    return(g)
  }

  el <- as.data.frame(edge_list)
  el$from <- as.character(el$from)
  el$to <- as.character(el$to)

  if (!is.null(vertex_data)) {
    vertex_data <- as.data.frame(vertex_data)
    vertex_data$name <- as.character(vertex_data$name)
    g <- igraph::graph_from_data_frame(
      el, directed = directed, vertices = vertex_data
    )
  } else {
    g <- igraph::graph_from_data_frame(el, directed = directed)
  }

  g
}


#' Convert an igraph object to an edge list
#'
#' @param graph An igraph object.
#'
#' @return A data.table with edge attributes including \code{from} and
#'   \code{to}.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, verbose = FALSE)
#' el <- as_edge_list(g)
#' head(el)
as_edge_list <- function(graph) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  el <- igraph::as_data_frame(graph, what = "edges")
  data.table::as.data.table(el)
}
