#' Build a TCR sequence-similarity network
#'
#' Constructs a TCR/BCR sequence-similarity network as an igraph object.
#' Edges connect sequences whose pairwise distance is within a specified
#' threshold, with optional V-gene partitioning for computational efficiency.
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
#' @param seq_col Column name for CDR3 amino acid sequences (character).
#' @param v_col Column name for V gene annotations (character).
#' @param id_col Optional column name for unique clonotype identifiers. If
#'   NULL, auto-generated from row indices.
#' @param count_col Optional column name for clonotype counts/frequencies.
#'   Stored as vertex attribute.
#' @param filter_v Logical. If TRUE, only compute edges between sequences
#'   sharing the same V gene. Default TRUE.
#' @param weight_mode Edge weighting strategy: \code{"binary"} (unweighted,
#'   presence/absence) or \code{"weighted"} (continuous weights = 1 -
#'   normalised distance).
#' @param threshold Distance threshold for edge inclusion. For normalised
#'   metrics, on \[0, 1\] scale (default 0.1). Sequences with distance
#'   <= threshold are connected.
#' @param method Distance metric: \code{"normalized_levenshtein"} (default),
#'   \code{"levenshtein"}, or \code{"hamming"}.
#' @param self_loops Logical. Include self-loops? Default FALSE.
#' @param verbose Logical. Print progress messages? Default TRUE.
#'
#' @return An \code{igraph} object with vertex attributes (\code{name},
#'   \code{cdr3_aa}, \code{v_gene}, \code{count}, \code{seq_length}),
#'   edge attributes (\code{distance}, \code{weight}, \code{method}), and
#'   graph attributes (\code{weight_mode}, \code{threshold}, \code{method},
#'   \code{n_input_sequences}, \code{filter_v}, \code{build_date},
#'   \code{immNephila_version}).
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
                          id_col = NULL,
                          count_col = NULL,
                          filter_v = TRUE,
                          weight_mode = c("binary", "weighted"),
                          threshold = 0.1,
                          method = c("normalized_levenshtein", "levenshtein",
                                     "hamming"),
                          self_loops = FALSE,
                          verbose = TRUE) {
  weight_mode <- match.arg(weight_mode)
  method <- match.arg(method)

  # Extract and standardise input from diverse sources
  if (.needs_extraction(data)) {
    data <- .extract_input(data, chains = chains, group.by = group.by)
  } else if (is.data.frame(data)) {
    data <- .standardize_colnames(as.data.frame(data))
  } else {
    stop("Unsupported input type: ", paste(class(data), collapse = "/"),
         ". Expected a data.frame, Seurat object, ",
         "SingleCellExperiment object, or combineTCR/combineBCR list.",
         call. = FALSE)
  }

  dt <- validate_input(data, seq_col = seq_col, v_col = v_col,
                        id_col = id_col, count_col = count_col,
                        filter_v = filter_v)
  n_input <- nrow(dt)

  # Deduplicate: collapse identical seq + v_gene, sum counts
  group_cols <- seq_col
  if (filter_v) group_cols <- c(group_cols, v_col)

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
      stop("method = 'hamming' requires all sequences to have equal length. ",
           "Found lengths: ", paste(sort(unique(lens)), collapse = ", "),
           call. = FALSE)
    }
  }

  if (verbose) {
    message("Building network: ", n_seqs, " unique sequences ",
            "(", n_input, " input rows)")
  }

  # Build edge list
  v_genes_vec <- if (filter_v) dt_dedup[[v_col]] else NULL

  el <- build_edge_list(
    sequences = seqs,
    v_genes = v_genes_vec,
    filter_v = filter_v,
    threshold = threshold,
    method = method,
    weight_mode = weight_mode,
    self_loops = self_loops
  )

  # Construct vertex data
  vertex_data <- data.table(
    name = as.character(seq_len(n_seqs)),
    cdr3_aa = seqs,
    count = dt_dedup[["count"]],
    seq_length = nchar(seqs)
  )
  if (filter_v) {
    vertex_data[["v_gene"]] <- dt_dedup[[v_col]]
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
  g <- igraph::set_graph_attr(g, "build_date", as.character(Sys.Date()))
  g <- igraph::set_graph_attr(g, "immNephila_version",
                               as.character(packageVersion("immNephila")))

  # Warnings
  n_edges <- igraph::ecount(g)
  n_singletons <- sum(igraph::degree(g) == 0)
  if (n_singletons > n_seqs * 0.5) {
    warning(round(n_singletons / n_seqs * 100, 1),
            "% of sequences are singletons (no edges). ",
            "Consider increasing threshold.", call. = FALSE)
  }
  if (n_edges > 1e6) {
    warning("Network has ", n_edges, " edges (>1M). ",
            "Consider decreasing threshold.", call. = FALSE)
  }

  if (verbose) {
    message("Network: ", igraph::vcount(g), " nodes, ",
            n_edges, " edges")
  }
  g
}


#' Build an edge list from sequences
#'
#' Lower-level function that computes pairwise distances and returns an
#' edge list without constructing the igraph object.
#'
#' @param sequences Character vector of CDR3 amino acid sequences.
#' @param v_genes Character vector of V gene annotations (same length as
#'   sequences). NULL if not using V-gene filtering.
#' @param filter_v Logical. If TRUE and v_genes provided, only compute
#'   distances within V-gene groups.
#' @param threshold Distance threshold for edge inclusion.
#' @param method Distance metric: `"normalized_levenshtein"`,
#'   `"levenshtein"`, or `"hamming"`.
#' @param weight_mode Edge weighting: `"binary"` or `"weighted"`.
#' @param self_loops Logical. Include self-loops? Default FALSE.
#' @param return_distances Logical. Include raw distance column? Default TRUE.
#'
#' @return A data.table with columns: `from`, `to`, `distance` (if
#'   `return_distances`), `weight`, and `v_gene` (if `filter_v`).
#'
#' @export
#'
#' @examples
#' seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY")
#' build_edge_list(seqs, threshold = 0.3, method = "normalized_levenshtein")
build_edge_list <- function(sequences,
                            v_genes = NULL,
                            filter_v = TRUE,
                            threshold = 0.1,
                            method = c("normalized_levenshtein",
                                       "levenshtein", "hamming"),
                            weight_mode = c("binary", "weighted"),
                            self_loops = FALSE,
                            return_distances = TRUE) {
  method <- match.arg(method)
  weight_mode <- match.arg(weight_mode)
  n <- length(sequences)

  if (n == 0) {
    dt_empty <- data.table::data.table(
      from = integer(0), to = integer(0),
      distance = numeric(0), weight = numeric(0)
    )
    if (!return_distances) dt_empty[, "distance" := NULL]
    return(dt_empty)
  }

  # Map method to immApex parameters
  immapex_normalize <- switch(method,
    normalized_levenshtein = "maxlen",
    levenshtein = "none",
    hamming = "none"
  )

  if (filter_v && !is.null(v_genes)) {
    # V-gene partitioned computation
    v_groups <- split(seq_len(n), v_genes)
    edge_parts <- lapply(names(v_groups), function(vg) {
      idx <- v_groups[[vg]]
      if (length(idx) < 2) return(NULL)
      sub_seqs <- sequences[idx]

      el <- .compute_edges_immapex(
        sub_seqs, threshold, method, immapex_normalize
      )

      if (is.null(el) || nrow(el) == 0) return(NULL)

      # Map local indices back to global
      el$from <- idx[as.integer(el$from)]
      el$to <- idx[as.integer(el$to)]
      el$v_gene <- vg
      el
    })
    edges <- data.table::rbindlist(edge_parts, fill = TRUE)
  } else {
    edges <- .compute_edges_immapex(
      sequences, threshold, method, immapex_normalize
    )
    if (!is.null(edges) && nrow(edges) > 0) {
      edges <- data.table::as.data.table(edges)
    }
  }

  if (is.null(edges) || nrow(edges) == 0) {
    dt <- data.table::data.table(
      from = integer(0), to = integer(0),
      distance = numeric(0), weight = numeric(0)
    )
    if (filter_v && !is.null(v_genes)) dt$v_gene <- character(0)
    if (!return_distances) dt[, distance := NULL]
    return(dt)
  }

  edges <- data.table::as.data.table(edges)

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
    if (method == "normalized_levenshtein") {
      edges$weight <- 1 - edges$distance
    } else {
      # For raw levenshtein/hamming, normalize by max sequence length in pair
      len_from <- nchar(sequences[edges$from])
      len_to <- nchar(sequences[edges$to])
      max_len <- pmax(len_from, len_to)
      edges$weight <- 1 - edges$distance / max_len
    }
    edges$weight <- pmax(edges$weight, 0)
  }

  if (!return_distances) {
    edges[, distance := NULL]
  }

  edges
}


#' Compute edges using immApex backend
#'
#' Calls \code{immApex::buildNetwork()} to compute pairwise distances
#' and returns edges within the specified distance threshold.
#' immApex versions may interpret the threshold parameter as either a
#' distance cutoff or a similarity cutoff, so we always re-filter the
#' returned edges ourselves to guarantee \code{distance <= threshold}.
#'
#' @param seqs Character vector of sequences.
#' @param threshold Numeric distance threshold.
#' @param method Distance method name.
#' @param normalize immApex normalize parameter.
#' @return data.table with from, to, distance columns or NULL.
#' @noRd
.compute_edges_immapex <- function(seqs, threshold, method, normalize) {
  n <- length(seqs)
  if (n < 2) return(NULL)

  dist_type <- if (method == "hamming") "hamming" else "levenshtein"

  el <- tryCatch(
    immApex::buildNetwork(
      input.sequences = seqs,
      threshold = threshold,
      dist_type = dist_type,
      normalize = normalize,
      output = "edges",
      weight = "dist"
    ),
    error = function(e) {
      # Fallback to stringdist if immApex fails
      .compute_edges_stringdist(seqs, threshold, method)
    }
  )

  if (is.null(el) || nrow(el) == 0) return(NULL)

  # Standardize column names
  names(el)[names(el) == "dist"] <- "distance"
  if (!"distance" %in% names(el) && "weight" %in% names(el)) {
    names(el)[names(el) == "weight"] <- "distance"
  }
  el <- data.table::as.data.table(el)

  # Ensure distances are normalised for normalized_levenshtein
  # immApex with normalize="maxlen" should already return normalised
  # values, but if the column contains raw edit distances, normalise now.
  if (method == "normalized_levenshtein" && "distance" %in% names(el)) {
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
    hamming = "hamming"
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
#' @param edge_list A data.frame or data.table with at least `from` and `to`
#'   columns (integer indices or character names).
#' @param vertex_data Optional data.frame of vertex attributes. Must contain
#'   a `name` column.
#' @param weight_mode Edge weighting mode (`"binary"` or `"weighted"`).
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
      g <- igraph::make_empty_graph(n = nrow(vertex_data), directed = directed)
      igraph::V(g)$name <- as.character(vertex_data$name)
      for (col in setdiff(names(vertex_data), "name")) {
        g <- igraph::set_vertex_attr(g, col, value = vertex_data[[col]])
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
    g <- igraph::graph_from_data_frame(el, directed = directed,
                                        vertices = vertex_data)
  } else {
    g <- igraph::graph_from_data_frame(el, directed = directed)
  }

  g
}


#' Convert an igraph object to an edge list
#'
#' @param graph An igraph object.
#'
#' @return A data.table with edge attributes including `from` and `to`.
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
