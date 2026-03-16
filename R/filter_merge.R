#' Filter a network by vertex/edge criteria
#'
#' Subset a network by degree, V gene, count, or component membership.
#'
#' @param graph An igraph object.
#' @param min_degree Minimum node degree to retain.
#' @param max_degree Maximum node degree to retain.
#' @param v_genes Character vector of V genes to keep.
#' @param min_count Minimum clonotype count to retain.
#' @param keep_largest_component Logical. If TRUE, retain only the largest
#'   connected component.
#'
#' @return A new igraph object with preserved attributes.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' g_filt <- filter_network(g, min_degree = 2)
filter_network <- function(graph,
                           min_degree = NULL,
                           max_degree = NULL,
                           v_genes = NULL,
                           min_count = NULL,
                           keep_largest_component = FALSE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }

  keep <- rep(TRUE, igraph::vcount(graph))

  if (!is.null(min_degree)) {
    deg <- igraph::degree(graph)
    keep <- keep & (deg >= min_degree)
  }
  if (!is.null(max_degree)) {
    deg <- igraph::degree(graph)
    keep <- keep & (deg <= max_degree)
  }
  if (!is.null(v_genes)) {
    vg <- igraph::vertex_attr(graph, "v_gene")
    if (is.null(vg)) {
      warning("No 'v_gene' vertex attribute found. Ignoring v_genes filter.",
              call. = FALSE)
    } else {
      keep <- keep & (vg %in% v_genes)
    }
  }
  if (!is.null(min_count)) {
    cnt <- igraph::vertex_attr(graph, "count")
    if (is.null(cnt)) {
      warning("No 'count' vertex attribute found. Ignoring min_count filter.",
              call. = FALSE)
    } else {
      keep <- keep & (cnt >= min_count)
    }
  }

  g <- igraph::induced_subgraph(graph, which(keep))

  if (keep_largest_component) {
    comp <- igraph::components(g)
    largest <- which.max(comp$csize)
    g <- igraph::induced_subgraph(g, which(comp$membership == largest))
  }

  g
}


#' Merge multiple networks
#'
#' Combine networks from different samples/patients into a single graph.
#' Shared nodes (same CDR3 sequence) are unified.
#'
#' @param ... igraph objects to merge.
#' @param graphs Alternatively, a list of igraph objects.
#' @param by Vertex attribute to match for node unification. Default
#'   `"cdr3_aa"`.
#' @param union_edges Logical. If TRUE, include edges from all networks.
#'
#' @return A merged igraph object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
#' g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' gm <- merge_networks(g1, g2)
merge_networks <- function(...,
                           graphs = NULL,
                           by = "cdr3_aa",
                           union_edges = TRUE) {
  if (is.null(graphs)) {
    graphs <- list(...)
  }
  if (length(graphs) < 2) {
    stop("At least two networks are required for merging.", call. = FALSE)
  }

  # Collect all vertex data and edge data
  all_verts <- list()
  all_edges <- list()

  for (i in seq_along(graphs)) {
    g <- graphs[[i]]
    if (!igraph::is_igraph(g)) {
      stop("Element ", i, " is not an igraph object.", call. = FALSE)
    }

    vdf <- igraph::as_data_frame(g, what = "vertices")
    edf <- igraph::as_data_frame(g, what = "edges")

    # Tag with source graph
    vdf$.source <- i
    edf$.source <- i

    all_verts[[i]] <- vdf
    all_edges[[i]] <- edf
  }

  # Combine vertices, deduplicate by `by` column
  vdf_all <- do.call(rbind, all_verts)
  if (!by %in% names(vdf_all)) {
    stop("Attribute '", by, "' not found in vertex data.", call. = FALSE)
  }

  # Deduplicate vertices by `by` column, assign new unified names
  vdf_all_dedup <- vdf_all[!duplicated(vdf_all[[by]]), ]
  # Create new unique names based on the `by` column values
  unified_names <- vdf_all_dedup[[by]]
  vdf_all_dedup$name <- unified_names

  # Build map: for each graph, original name -> unified name via `by` value
  # Remap edges
  edf_all <- do.call(rbind, all_edges)
  from_unified <- character(nrow(edf_all))
  to_unified <- character(nrow(edf_all))
  for (i in seq_along(graphs)) {
    g <- graphs[[i]]
    vdf <- igraph::as_data_frame(g, what = "vertices")
    # Map original name -> by value -> unified name
    by_vals <- setNames(vdf[[by]], vdf$name)
    mask <- edf_all$.source == i
    from_unified[mask] <- by_vals[edf_all$from[mask]]
    to_unified[mask] <- by_vals[edf_all$to[mask]]
  }

  edf_all$from <- from_unified
  edf_all$to <- to_unified
  edf_all$.source <- NULL

  # Deduplicate edges
  edge_key <- paste(pmin(edf_all$from, edf_all$to),
                    pmax(edf_all$from, edf_all$to), sep = "---")
  edf_all <- edf_all[!duplicated(edge_key), ]

  # Remove internal columns
  vdf_all_dedup$.source <- NULL

  g_merged <- igraph::graph_from_data_frame(edf_all, directed = FALSE,
                                             vertices = vdf_all_dedup)
  igraph::simplify(g_merged, remove.multiple = TRUE, remove.loops = TRUE)
}
