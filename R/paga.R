#' Compute PAGA-style inter-community connectivity
#'
#' For each pair of communities, compute the ratio of observed
#' inter-community edges to the expected count under a null model.
#'
#' @param graph An igraph object.
#' @param membership Integer vector of community assignments.
#' @param expected_model Null model: `"erdos_renyi"` or `"configuration"`.
#' @param normalize If TRUE, return observed/expected ratios. If FALSE,
#'   return raw counts.
#'
#' @return A square matrix (n_communities x n_communities) of class
#'   `"immNephila_paga_matrix"`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' comm <- detect_communities(g, resolution = 1.0)
#' pc <- paga_connectivity(g, comm$membership)
paga_connectivity <- function(graph,
                              membership,
                              expected_model = c("erdos_renyi",
                                                  "configuration"),
                              normalize = TRUE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  expected_model <- match.arg(expected_model)

  n <- igraph::vcount(graph)
  if (length(membership) != n) {
    stop("membership length (", length(membership),
         ") must equal number of nodes (", n, ").", call. = FALSE)
  }

  comm_ids <- sort(unique(membership))
  k <- length(comm_ids)
  comm_map <- match(membership, comm_ids)

  # Get edge list
  el <- igraph::as_data_frame(graph, what = "edges")
  v_names <- igraph::V(graph)$name
  if (is.null(v_names)) {
    v_names <- as.character(seq_len(n))
  }
  from_idx <- match(as.character(el$from), v_names)
  to_idx <- match(as.character(el$to), v_names)

  # Use edge weights if available
  has_weights <- "weight" %in% names(el)

  # Build observed connectivity matrix
  obs <- matrix(0, nrow = k, ncol = k)
  rownames(obs) <- colnames(obs) <- comm_ids

  for (e in seq_len(nrow(el))) {
    ci <- comm_map[from_idx[e]]
    cj <- comm_map[to_idx[e]]
    w <- if (has_weights) el$weight[e] else 1
    obs[ci, cj] <- obs[ci, cj] + w
    if (ci != cj) obs[cj, ci] <- obs[cj, ci] + w
  }

  if (!normalize) {
    class(obs) <- c("immNephila_paga_matrix", "matrix")
    return(obs)
  }

  # Compute expected connectivity
  comm_sizes <- table(membership)[as.character(comm_ids)]
  m <- igraph::ecount(graph)
  density <- igraph::edge_density(graph)

  expected <- matrix(0, nrow = k, ncol = k)
  rownames(expected) <- colnames(expected) <- comm_ids

  if (expected_model == "erdos_renyi") {
    for (i in seq_len(k)) {
      ni <- as.numeric(comm_sizes[i])
      for (j in i:k) {
        nj <- as.numeric(comm_sizes[j])
        if (i == j) {
          exp_val <- ni * (ni - 1) / 2 * density
        } else {
          exp_val <- ni * nj * density
        }
        expected[i, j] <- expected[j, i] <- max(exp_val, 1e-10)
      }
    }
  } else {
    # Configuration model: expected proportional to degree sums
    deg <- igraph::degree(graph)
    comm_degree_sum <- tapply(deg, membership, sum)
    comm_degree_sum <- comm_degree_sum[as.character(comm_ids)]
    total_degree <- sum(deg)

    for (i in seq_len(k)) {
      for (j in i:k) {
        if (i == j) {
          di <- as.numeric(comm_degree_sum[i])
          exp_val <- di * (di - 1) / (2 * total_degree)
        } else {
          exp_val <- as.numeric(comm_degree_sum[i]) *
                     as.numeric(comm_degree_sum[j]) / total_degree
        }
        expected[i, j] <- expected[j, i] <- max(exp_val, 1e-10)
      }
    }
  }

  result <- obs / expected
  class(result) <- c("immNephila_paga_matrix", "matrix")
  result
}


#' Build a coarse-grained PAGA graph
#'
#' Construct a graph where each node is a community and edges represent
#' inter-community connectivity exceeding a threshold.
#'
#' @param graph The original fine-resolution igraph object.
#' @param membership Community assignments (integer vector).
#' @param connectivity Pre-computed PAGA connectivity matrix. If NULL,
#'   computed internally.
#' @param threshold Minimum connectivity to include an edge. Default 1.0
#'   (above random expectation).
#' @param node_sizes If TRUE, set node sizes proportional to community sizes.
#' @param aggregate_attributes If TRUE, aggregate vertex attributes from
#'   the fine graph.
#'
#' @return An igraph object (the PAGA graph).
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' comm <- detect_communities(g, resolution = 1.0)
#' pg <- build_paga_graph(g, comm$membership)
build_paga_graph <- function(graph,
                             membership,
                             connectivity = NULL,
                             threshold = 1.0,
                             node_sizes = TRUE,
                             aggregate_attributes = TRUE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  n <- igraph::vcount(graph)
  if (length(membership) != n) {
    stop("membership length must equal number of nodes.", call. = FALSE)
  }

  comm_ids <- sort(unique(membership))
  k <- length(comm_ids)

  if (is.null(connectivity)) {
    connectivity <- paga_connectivity(graph, membership)
  }

  # Build edge list from connectivity matrix
  edges <- list()
  for (i in seq_len(k - 1)) {
    for (j in (i + 1):k) {
      if (connectivity[i, j] >= threshold) {
        edges[[length(edges) + 1]] <- data.frame(
          from = as.character(comm_ids[i]),
          to = as.character(comm_ids[j]),
          connectivity = connectivity[i, j],
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(edges) > 0) {
    edge_df <- do.call(rbind, edges)
  } else {
    edge_df <- data.frame(from = character(0), to = character(0),
                          connectivity = numeric(0),
                          stringsAsFactors = FALSE)
  }

  # Build vertex data
  comm_sizes <- table(membership)[as.character(comm_ids)]
  vertex_df <- data.frame(
    name = as.character(comm_ids),
    community_id = comm_ids,
    size = as.integer(comm_sizes),
    stringsAsFactors = FALSE
  )

  # Aggregate attributes
  if (aggregate_attributes) {
    cdr3 <- igraph::vertex_attr(graph, "cdr3_aa")
    count <- igraph::vertex_attr(graph, "count")
    v_gene <- igraph::vertex_attr(graph, "v_gene")
    deg <- igraph::degree(graph)

    for (i in seq_len(k)) {
      idx <- which(membership == comm_ids[i])

      if (!is.null(v_gene)) {
        vg_tab <- table(v_gene[idx])
        # table() drops NA by default, so a community whose vertices all have
        # NA/empty v_gene yields an empty table and which.max() returns
        # integer(0); guard so the assignment gets NA rather than character(0).
        dom <- names(which.max(vg_tab))
        vertex_df$dominant_v_gene[i] <- if (length(dom)) dom else NA_character_
      }
      if (!is.null(count)) {
        vertex_df$mean_count[i] <- mean(count[idx], na.rm = TRUE)
      }
      vertex_df$degree_entropy[i] <- shannon_entropy(tabulate(deg[idx] + 1))
    }

    # Store CDR3 sequences as list column
    seq_lists <- lapply(comm_ids, function(cid) {
      idx <- which(membership == cid)
      if (!is.null(cdr3)) cdr3[idx] else character(0)
    })
  }

  pg <- igraph::graph_from_data_frame(edge_df, directed = FALSE,
                                       vertices = vertex_df)

  # Store graph attributes
  pg <- igraph::set_graph_attr(pg, "threshold", threshold)
  pg <- igraph::set_graph_attr(pg, "n_fine_nodes", n)
  pg <- igraph::set_graph_attr(pg, "n_fine_edges", igraph::ecount(graph))

  pg
}


#' Multi-resolution PAGA feature extraction
#'
#' Run PAGA at multiple resolutions and extract topological features
#' at each level.
#'
#' @param graph An igraph object from [build_network()].
#' @param resolutions Numeric vector of resolution parameters.
#' @param method Community detection method.
#' @param objective Optimization objective for Leiden.
#' @param threshold PAGA connectivity threshold.
#'
#' @return A named list of class `"immNephila_multires"` with one element
#'   per resolution plus `hierarchical_consistency` and
#'   `resolution_stability`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' mr <- multires_paga_features(g, resolutions = c(0.05, 0.5))
multires_paga_features <- function(graph,
                                   resolutions = c(0.05, 0.5, 5.0),
                                   method = c("leiden", "louvain"),
                                   objective = c("cpm", "modularity"),
                                   threshold = 1.0) {
  method <- match.arg(method)
  objective <- match.arg(objective)

  n <- igraph::vcount(graph)
  m <- igraph::ecount(graph)

  levels <- list()
  memberships <- list()

  for (i in seq_along(resolutions)) {
    res <- resolutions[i]
    comm <- detect_communities(graph, method = method, resolution = res,
                                objective = objective)
    pg <- build_paga_graph(graph, comm$membership, threshold = threshold)

    # Extract features
    conn <- paga_connectivity(graph, comm$membership)
    inter_edges <- sum(conn[upper.tri(conn)]) > 0
    deg_within <- tapply(igraph::degree(graph), comm$membership, function(d) {
      shannon_entropy(tabulate(d + 1))
    })
    clust_within <- tapply(
      igraph::transitivity(graph, type = "local"),
      comm$membership,
      function(x) mean(x, na.rm = TRUE)
    )

    # Count inter-community edges
    el <- igraph::as_data_frame(graph, what = "edges")
    v_names <- igraph::V(graph)$name
    if (is.null(v_names)) v_names <- as.character(seq_len(n))
    from_comm <- comm$membership[match(as.character(el$from), v_names)]
    to_comm <- comm$membership[match(as.character(el$to), v_names)]
    n_inter <- sum(from_comm != to_comm)

    features <- c(
      n_communities = comm$n_communities,
      modularity = comm$modularity,
      community_size_entropy = shannon_entropy(as.numeric(comm$sizes)),
      community_size_gini = gini_coefficient(as.numeric(comm$sizes)),
      max_community_fraction = max(comm$sizes) / n,
      paga_density = igraph::edge_density(pg),
      paga_mean_connectivity = if (igraph::ecount(pg) > 0) {
        mean(igraph::E(pg)$connectivity)
      } else 0,
      paga_max_connectivity = if (igraph::ecount(pg) > 0) {
        max(igraph::E(pg)$connectivity)
      } else 0,
      paga_n_edges = igraph::ecount(pg),
      inter_community_fraction = n_inter / max(m, 1),
      community_degree_entropy = mean(deg_within, na.rm = TRUE),
      mean_community_clustering = mean(clust_within, na.rm = TRUE)
    )

    # --- Paired-chain features ---
    is_paired <- identical(igraph::graph_attr(graph, "chain_mode"), "paired")
    dominant_chain <- igraph::E(graph)$dominant_chain
    if (is_paired && !is.null(dominant_chain)) {
      paired_feats <- .compute_paired_chain_features(
        graph, comm$membership, from_comm, to_comm, dominant_chain
      )
      features <- c(features, paired_feats)
    }

    levels[[paste0("resolution_", res)]] <- list(
      communities = comm,
      paga_graph = pg,
      features = features
    )
    memberships[[i]] <- comm$membership
  }

  # Hierarchical consistency
  if (length(memberships) >= 2) {
    hc <- hierarchical_consistency(memberships = memberships, method = "ari")
    ns <- hierarchical_consistency(memberships = memberships, method = "nmi")
  } else {
    hc <- NA_real_
    ns <- NA_real_
  }

  result <- c(levels, list(
    hierarchical_consistency = hc,
    resolution_stability = ns
  ))
  class(result) <- "immNephila_multires"
  result
}


#' @export
print.immNephila_multires <- function(x, ...) {
  cat("immNephila Multi-Resolution PAGA Features\n")
  cat(strrep("-", 40), "\n")
  res_names <- grep("^resolution_[0-9]", names(x), value = TRUE)
  for (rn in res_names) {
    cat(rn, ": ", x[[rn]]$communities$n_communities, " communities\n",
        sep = "")
  }
  if (!is.null(x$hierarchical_consistency) &&
      !all(is.na(x$hierarchical_consistency))) {
    cat("Hierarchical consistency (ARI):\n")
    if (is.matrix(x$hierarchical_consistency)) {
      print(round(x$hierarchical_consistency, 3))
    } else {
      cat(" ", round(x$hierarchical_consistency, 3), "\n")
    }
  }
  invisible(x)
}


#' Compute hierarchical consistency between partitions
#'
#' @param ... Two or more membership vectors.
#' @param memberships Alternatively, a list of membership vectors.
#' @param method Comparison metric: `"ari"` (Adjusted Rand Index),
#'   `"nmi"` (Normalized Mutual Information), or `"vi"` (Variation
#'   of Information).
#'
#' @return A single numeric (if 2 inputs) or a symmetric matrix.
#' @export
#'
#' @examples
#' m1 <- c(1, 1, 1, 2, 2, 2)
#' m2 <- c(1, 1, 2, 2, 3, 3)
#' hierarchical_consistency(m1, m2, method = "ari")
hierarchical_consistency <- function(...,
                                     memberships = NULL,
                                     method = c("ari", "nmi", "vi")) {
  method <- match.arg(method)

  if (is.null(memberships)) {
    memberships <- list(...)
  }
  if (length(memberships) < 2) {
    stop("At least two membership vectors are required.", call. = FALSE)
  }

  # Validate lengths
  lens <- vapply(memberships, length, integer(1))
  if (length(unique(lens)) > 1) {
    stop("All membership vectors must have the same length.", call. = FALSE)
  }

  k <- length(memberships)
  if (k == 2) {
    return(.compare_partitions(memberships[[1]], memberships[[2]], method))
  }

  # Pairwise comparison matrix
  result <- matrix(NA_real_, nrow = k, ncol = k)
  for (i in seq_len(k)) {
    result[i, i] <- if (method == "vi") 0 else 1
    for (j in seq_len(i - 1)) {
      val <- .compare_partitions(memberships[[i]], memberships[[j]], method)
      result[i, j] <- result[j, i] <- val
    }
  }
  result
}


#' Compare two partitions
#' @noRd
.compare_partitions <- function(m1, m2, method) {
  if (method == "ari") {
    .adjusted_rand_index(m1, m2)
  } else if (method == "nmi") {
    .normalized_mutual_info(m1, m2)
  } else {
    .variation_of_information(m1, m2)
  }
}


#' Adjusted Rand Index
#' @noRd
.adjusted_rand_index <- function(m1, m2) {
  tab <- table(m1, m2)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2))
  c <- sum(choose(colSums(tab), 2))
  n <- length(m1)
  d <- choose(n, 2)
  expected <- b * c / d
  max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}


#' Normalized Mutual Information
#' @noRd
.normalized_mutual_info <- function(m1, m2) {
  tab <- table(m1, m2)
  n <- sum(tab)
  p_ij <- tab / n
  p_i <- rowSums(tab) / n
  p_j <- colSums(tab) / n

  mi <- 0
  for (i in seq_len(nrow(tab))) {
    for (j in seq_len(ncol(tab))) {
      if (p_ij[i, j] > 0) {
        mi <- mi + p_ij[i, j] * log2(p_ij[i, j] / (p_i[i] * p_j[j]))
      }
    }
  }

  h1 <- -sum(p_i[p_i > 0] * log2(p_i[p_i > 0]))
  h2 <- -sum(p_j[p_j > 0] * log2(p_j[p_j > 0]))

  if (h1 + h2 == 0) return(1)
  2 * mi / (h1 + h2)
}


#' Variation of Information
#' @noRd
.variation_of_information <- function(m1, m2) {
  tab <- table(m1, m2)
  n <- sum(tab)
  p_ij <- tab / n
  p_i <- rowSums(tab) / n
  p_j <- colSums(tab) / n

  vi <- 0
  for (i in seq_len(nrow(tab))) {
    for (j in seq_len(ncol(tab))) {
      if (p_ij[i, j] > 0) {
        vi <- vi - p_ij[i, j] * log2(p_ij[i, j] / p_i[i]) -
                   p_ij[i, j] * log2(p_ij[i, j] / p_j[j])
      }
    }
  }
  vi
}


#' Compute paired-chain features for PAGA
#'
#' Per-community features quantifying alpha vs beta chain dominance.
#'
#' @param graph igraph with \code{dominant_chain} edge attribute.
#' @param membership Community assignments.
#' @param from_comm Community of edge source nodes.
#' @param to_comm Community of edge target nodes.
#' @param dominant_chain Character vector of dominant chain per edge.
#' @return Named numeric vector of paired-chain features.
#' @noRd
.compute_paired_chain_features <- function(graph, membership,
                                            from_comm, to_comm,
                                            dominant_chain) {
  comm_ids <- sort(unique(membership))
  k <- length(comm_ids)

  # Per-community alpha fraction of intra-community edges
  alpha_fracs <- numeric(k)
  names(alpha_fracs) <- comm_ids

  for (ci in seq_along(comm_ids)) {
    cid <- comm_ids[ci]
    intra <- which(from_comm == cid & to_comm == cid)
    if (length(intra) == 0) {
      alpha_fracs[ci] <- NA_real_
      next
    }
    alpha_fracs[ci] <- mean(dominant_chain[intra] == "alpha")
  }

  # Global alpha fraction
  global_alpha_frac <- mean(dominant_chain == "alpha", na.rm = TRUE)

  # Chain dominance entropy: Shannon entropy of (alpha_frac, 1-alpha_frac)
  # per community, then average
  chain_entropies <- vapply(alpha_fracs, function(af) {
    if (is.na(af)) return(0)
    p <- c(af, 1 - af)
    p <- p[p > 0]
    -sum(p * log2(p))
  }, numeric(1))
  chain_dominance_entropy <- mean(chain_entropies, na.rm = TRUE)

  # Cross-chain communities: communities with balanced contribution
  # (neither alpha nor beta > 70%)
  valid_fracs <- alpha_fracs[!is.na(alpha_fracs)]
  cross_chain_communities <- sum(valid_fracs >= 0.3 & valid_fracs <= 0.7)

  c(
    alpha_fraction = global_alpha_frac,
    chain_dominance_entropy = chain_dominance_entropy,
    cross_chain_communities = cross_chain_communities
  )
}


#' Chain-partition consistency
#'
#' Partition edges by dominant chain, run community detection on each
#' subset independently, compare the resulting partitions via ARI.
#'
#' @param graph igraph with \code{dominant_chain} edge attribute.
#' @param method Community detection method.
#' @param resolution Resolution parameter.
#' @param objective Leiden objective.
#'
#' @return Scalar ARI value comparing alpha-edge and beta-edge partitions.
#' @export
chain_partition_consistency <- function(graph,
                                        method = c("leiden", "louvain"),
                                        resolution = 1.0,
                                        objective = c("cpm", "modularity")) {
  method <- match.arg(method)
  objective <- match.arg(objective)

  dominant_chain <- igraph::E(graph)$dominant_chain
  if (is.null(dominant_chain)) {
    stop("Graph does not have 'dominant_chain' edge attribute. ",
         "Use a paired-chain network.", call. = FALSE)
  }

  # Create alpha-only and beta-only subgraphs
  alpha_edges <- which(dominant_chain == "alpha")
  beta_edges <- which(dominant_chain == "beta")

  if (length(alpha_edges) == 0 || length(beta_edges) == 0) {
    return(NA_real_)
  }

  g_alpha <- igraph::subgraph_from_edges(graph, alpha_edges, delete.vertices = FALSE)
  g_beta  <- igraph::subgraph_from_edges(graph, beta_edges, delete.vertices = FALSE)

  comm_alpha <- detect_communities(g_alpha, method = method,
                                    resolution = resolution,
                                    objective = objective)
  comm_beta  <- detect_communities(g_beta, method = method,
                                    resolution = resolution,
                                    objective = objective)

  .adjusted_rand_index(comm_alpha$membership, comm_beta$membership)
}
