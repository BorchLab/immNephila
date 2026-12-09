#' Aggregate fine-graph edges to community pairs
#'
#' Sums edge weight between every pair of communities that share at least one
#' edge and attaches the null-model expectation to those pairs only. Pairs with
#' no shared edge have observed = 0 and therefore ratio = 0, so they never need
#' to be stored. Time and memory are O(m + K), not O(K^2).
#'
#' @param graph igraph object.
#' @param membership Community assignment per vertex.
#' @param expected_model `"erdos_renyi"` or `"configuration"`.
#' @param el Optional two-column integer edge list (vertex indices) to reuse.
#' @return List with `comm_ids`, `k`, `comm_map`, `sizes` and `pairs`, a
#'   data.frame with columns `i <= j` (community indices), `obs`, `expected`
#'   and `ratio`, sorted by `i` then `j`.
#' @noRd
.paga_aggregate <- function(graph, membership,
                            expected_model = "erdos_renyi", el = NULL) {
  n <- igraph::vcount(graph)
  comm_ids <- sort(unique(membership))
  k <- length(comm_ids)
  comm_map <- match(membership, comm_ids)
  sizes <- tabulate(comm_map, nbins = k)

  if (is.null(el)) el <- igraph::as_edgelist(graph, names = FALSE)
  w <- igraph::E(graph)$weight
  has_weights <- !is.null(w)
  if (!has_weights) w <- rep(1, nrow(el))

  if (nrow(el) == 0) {
    pairs <- data.frame(i = integer(0), j = integer(0), obs = numeric(0),
                        expected = numeric(0), ratio = numeric(0))
    return(list(comm_ids = comm_ids, k = k, comm_map = comm_map,
                sizes = sizes, pairs = pairs))
  }

  ci <- comm_map[el[, 1]]
  cj <- comm_map[el[, 2]]
  # sparseMatrix() sums duplicated (i, j) entries: one compiled pass over edges
  acc <- Matrix::sparseMatrix(i = pmin(ci, cj), j = pmax(ci, cj), x = w,
                              dims = c(k, k))
  trip <- Matrix::summary(acc)
  ord <- order(trip$i, trip$j)
  pi <- trip$i[ord]
  pj <- trip$j[ord]
  obs <- trip$x[ord]
  diag_pair <- pi == pj

  if (expected_model == "erdos_renyi") {
    # Weight per possible vertex pair. Equals the edge density for an
    # unweighted simple graph, and keeps obs and expected in the same units
    # when edges carry weights.
    n_pairs <- n * (n - 1) / 2
    density <- if (n_pairs > 0) sum(w) / n_pairs else 0
    ni <- as.numeric(sizes[pi])
    nj <- as.numeric(sizes[pj])
    expected <- ifelse(diag_pair, ni * (ni - 1) / 2 * density,
                       ni * nj * density)
  } else {
    deg <- if (has_weights) {
      igraph::strength(graph, weights = w)
    } else {
      igraph::degree(graph)
    }
    comm_deg <- as.numeric(rowsum(as.numeric(deg), comm_map,
                                  reorder = TRUE)[, 1])
    total_degree <- sum(deg)
    di <- comm_deg[pi]
    dj <- comm_deg[pj]
    expected <- ifelse(diag_pair, di * (di - 1) / (2 * total_degree),
                       di * dj / total_degree)
  }
  expected <- pmax(expected, 1e-10)

  pairs <- data.frame(i = pi, j = pj, obs = obs, expected = expected,
                      ratio = obs / expected)
  list(comm_ids = comm_ids, k = k, comm_map = comm_map, sizes = sizes,
       pairs = pairs)
}


#' Shannon entropy of the degree distribution inside each community
#' @param deg Vertex degrees.
#' @param comm_map Community index (1..k) per vertex.
#' @param k Number of communities.
#' @return Numeric vector of length k.
#' @noRd
.community_degree_entropy <- function(deg, comm_map, k) {
  cnt <- data.table::data.table(comm = comm_map, deg = deg)
  cnt <- cnt[, .N, by = c("comm", "deg")]
  sizes <- tabulate(comm_map, nbins = k)
  p <- cnt$N / sizes[cnt$comm]
  out <- numeric(k)
  h <- rowsum(-p * log2(p), cnt$comm, reorder = TRUE)
  out[as.integer(rownames(h))] <- h[, 1]
  out
}


#' Compute PAGA-style inter-community connectivity
#'
#' For each pair of communities, compute the ratio of observed
#' inter-community edges to the expected count under a null model.
#'
#' Edges are aggregated to community pairs with a sparse accumulate, so the
#' cost is O(m + K) until the result is returned. The default return is a
#' dense K x K matrix, which needs \eqn{8K^2} bytes. For partitions with many
#' communities use `sparse = TRUE`.
#'
#' @param graph An igraph object.
#' @param membership Integer vector of community assignments.
#' @param expected_model Null model: `"erdos_renyi"` or `"configuration"`.
#'   With edge weights, the Erdos-Renyi expectation uses total weight per
#'   possible vertex pair and the configuration model uses vertex strength, so
#'   observed and expected share units.
#' @param normalize If TRUE, return observed/expected ratios. If FALSE,
#'   return raw counts.
#' @param sparse If TRUE, return a symmetric sparse `Matrix` that stores only
#'   community pairs sharing at least one edge. If FALSE (default), return a
#'   dense matrix and stop when it would exceed
#'   `getOption("immNephila.max_dense_gb", 4)`.
#'
#' @return A square matrix (n_communities x n_communities) of class
#'   `"immNephila_paga_matrix"`, or a sparse symmetric `Matrix` when
#'   `sparse = TRUE`.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' comm <- detect_communities(g, resolution = 0.5)
#' pc <- paga_connectivity(g, comm$membership)
paga_connectivity <- function(graph,
                              membership,
                              expected_model = c("erdos_renyi",
                                                  "configuration"),
                              normalize = TRUE,
                              sparse = FALSE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  expected_model <- match.arg(expected_model)

  n <- igraph::vcount(graph)
  if (length(membership) != n) {
    stop("membership length (", length(membership),
         ") must equal number of nodes (", n, ").", call. = FALSE)
  }

  agg <- .paga_aggregate(graph, membership, expected_model)
  k <- agg$k
  pairs <- agg$pairs
  value <- if (normalize) pairs$ratio else pairs$obs
  dn <- list(as.character(agg$comm_ids), as.character(agg$comm_ids))

  if (sparse) {
    return(Matrix::sparseMatrix(i = pairs$i, j = pairs$j, x = value,
                                dims = c(k, k), symmetric = TRUE,
                                dimnames = dn))
  }

  .check_dense(k, k, what = "The dense PAGA connectivity matrix",
               hint = "Use `sparse = TRUE`.")
  result <- matrix(0, nrow = k, ncol = k, dimnames = dn)
  result[cbind(pairs$i, pairs$j)] <- value
  result[cbind(pairs$j, pairs$i)] <- value
  class(result) <- c("immNephila_paga_matrix", "matrix")
  result
}


#' Build a coarse-grained PAGA graph
#'
#' Construct a graph where each node is a community and edges represent
#' inter-community connectivity exceeding a threshold.
#'
#' With `connectivity = NULL` and `threshold > 0` the graph is built straight
#' from the sparse community-pair aggregate and no K x K matrix is formed.
#' A `threshold <= 0` keeps every community pair, which is K(K-1)/2 edges.
#'
#' @param graph The original fine-resolution igraph object.
#' @param membership Community assignments (integer vector).
#' @param connectivity Pre-computed PAGA connectivity matrix (dense, or sparse
#'   from `paga_connectivity(sparse = TRUE)`). If NULL, computed internally.
#' @param threshold Minimum connectivity to include an edge. Default 1.0
#'   (above random expectation).
#' @param node_sizes Deprecated and ignored. Community sizes are always stored
#'   in the `size` vertex attribute.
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
#' comm <- detect_communities(g, resolution = 0.5)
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
  if (!missing(node_sizes)) {
    warning("`node_sizes` is deprecated and ignored.", call. = FALSE)
  }
  .build_paga_graph(graph, membership, connectivity = connectivity,
                    threshold = threshold,
                    aggregate_attributes = aggregate_attributes)
}


#' Worker behind build_paga_graph()
#'
#' `agg` and `deg` let multires_paga_features() pass in work it has already
#' done once for the whole graph.
#' @noRd
.build_paga_graph <- function(graph, membership, connectivity = NULL,
                              threshold = 1.0, aggregate_attributes = TRUE,
                              agg = NULL, deg = NULL) {
  n <- igraph::vcount(graph)
  comm_ids <- sort(unique(membership))
  k <- length(comm_ids)
  comm_map <- match(membership, comm_ids)

  # --- Edges between communities -----------------------------------------
  if (!is.null(connectivity)) {
    if (inherits(connectivity, "Matrix")) {
      trip <- Matrix::summary(Matrix::triu(
        methods::as(connectivity, "generalMatrix"), k = 1
      ))
      ei <- trip$i
      ej <- trip$j
      ev <- trip$x
      if (threshold <= 0) {
        stop("`threshold` must be > 0 with a sparse `connectivity`.",
             call. = FALSE)
      }
    } else {
      connectivity <- unclass(connectivity)
      idx <- which(upper.tri(connectivity), arr.ind = TRUE)
      ei <- idx[, 1]
      ej <- idx[, 2]
      ev <- connectivity[idx]
    }
  } else if (threshold <= 0) {
    # Every pair qualifies, including pairs with no shared edge (ratio 0).
    .check_dense(k, k, what = "A PAGA graph with `threshold <= 0`",
                 hint = "Use a positive `threshold`.")
    if (is.null(agg)) agg <- .paga_aggregate(graph, membership)
    full <- matrix(0, nrow = k, ncol = k)
    full[cbind(agg$pairs$i, agg$pairs$j)] <- agg$pairs$ratio
    idx <- which(upper.tri(full), arr.ind = TRUE)
    ei <- idx[, 1]
    ej <- idx[, 2]
    ev <- full[idx]
  } else {
    if (is.null(agg)) agg <- .paga_aggregate(graph, membership)
    ei <- agg$pairs$i
    ej <- agg$pairs$j
    ev <- agg$pairs$ratio
  }

  keep <- which(ei < ej & ev >= threshold)
  keep <- keep[order(ei[keep], ej[keep])]
  edge_df <- data.frame(
    from = as.character(comm_ids[ei[keep]]),
    to = as.character(comm_ids[ej[keep]]),
    connectivity = as.numeric(ev[keep]),
    stringsAsFactors = FALSE
  )

  # --- Vertices -----------------------------------------------------------
  vertex_df <- data.frame(
    name = as.character(comm_ids),
    community_id = comm_ids,
    size = tabulate(comm_map, nbins = k),
    stringsAsFactors = FALSE
  )

  if (aggregate_attributes) {
    count <- igraph::vertex_attr(graph, "count")
    v_gene <- igraph::vertex_attr(graph, "v_gene")
    if (is.null(deg)) deg <- igraph::degree(graph)

    if (!is.null(v_gene)) {
      # Most frequent non-NA V gene per community. Ties go to the gene that
      # sorts first, matching names(which.max(table(.))).
      ok <- !is.na(v_gene)
      dom <- rep(NA_character_, k)
      if (any(ok)) {
        vg <- data.table::data.table(comm = comm_map[ok],
                                     v = as.character(v_gene[ok]))
        vg <- as.data.frame(vg[, .N, by = c("comm", "v")])
        vg <- vg[order(vg$comm, -vg$N, vg$v), , drop = FALSE]
        vg <- vg[!duplicated(vg$comm), , drop = FALSE]
        dom[vg$comm] <- vg$v
      }
      vertex_df$dominant_v_gene <- dom
    }
    if (!is.null(count)) {
      ok <- !is.na(count)
      s <- numeric(k)
      cnt_n <- numeric(k)
      if (any(ok)) {
        rs <- rowsum(as.numeric(count[ok]), comm_map[ok], reorder = TRUE)
        s[as.integer(rownames(rs))] <- rs[, 1]
        cnt_n <- tabulate(comm_map[ok], nbins = k)
      }
      vertex_df$mean_count <- s / cnt_n
    }
    vertex_df$degree_entropy <- .community_degree_entropy(deg, comm_map, k)
  }

  pg <- igraph::graph_from_data_frame(edge_df, directed = FALSE,
                                       vertices = vertex_df)

  pg <- igraph::set_graph_attr(pg, "threshold", threshold)
  pg <- igraph::set_graph_attr(pg, "n_fine_nodes", n)
  pg <- igraph::set_graph_attr(pg, "n_fine_edges", igraph::ecount(graph))

  pg
}


#' Names of the per-resolution PAGA features
#' @noRd
.paga_feature_names <- function(paired = FALSE) {
  base <- c("n_communities", "modularity", "community_size_entropy",
            "community_size_gini", "max_community_fraction", "paga_density",
            "paga_mean_connectivity", "paga_max_connectivity", "paga_n_edges",
            "inter_community_fraction", "community_degree_entropy",
            "mean_community_clustering")
  if (paired) {
    base <- c(base, "alpha_fraction", "chain_dominance_entropy",
              "cross_chain_communities")
  }
  base
}


#' Multi-resolution PAGA feature extraction
#'
#' Run PAGA at multiple resolutions and extract topological features
#' at each level.
#'
#' @section Degenerate partitions:
#' A level with one community per node (K = n) or a single community (K = 1)
#' carries no information about structure. Its features are set to `NA`, no
#' PAGA graph is built, and a warning is raised. Under the CPM objective this
#' always happens once the resolution reaches the largest edge weight: CPM
#' maximises \eqn{Q = \sum_c [e_c - \gamma \binom{n_c}{2}]}, so joining two
#' nodes linked by weight \eqn{w} changes \eqn{Q} by \eqn{w - \gamma}, which
#' is never positive when \eqn{\gamma \geq \max(w)}. Similarity weights from
#' [build_network()] lie in (0, 1], so resolutions of 1 or more are
#' degenerate.
#'
#' @section Fixed-length output:
#' `features_only = TRUE` returns one flat named numeric vector. Its length
#' depends only on the arguments, never on the graph: 12 features per
#' resolution (15 for paired-chain graphs), then one ARI and one NMI value
#' per pair of resolutions. Elements are named `res<resolution>_<feature>`,
#' `ari_<r1>_<r2>` and `nmi_<r1>_<r2>`.
#'
#' @param graph An igraph object from [build_network()].
#' @param resolutions Numeric vector of resolution parameters.
#' @param method Community detection method.
#' @param objective Optimization objective for Leiden.
#' @param threshold PAGA connectivity threshold.
#' @param features_only If TRUE, return only the flat feature vector and drop
#'   memberships and PAGA graphs.
#' @param seed Optional integer seed passed to [detect_communities()] so the
#'   partitions are reproducible.
#'
#' @return A named list of class `"immNephila_multires"` with one element
#'   per resolution plus `hierarchical_consistency` and
#'   `resolution_stability`. Each resolution element holds `communities`,
#'   `paga_graph` (NULL for a degenerate level), `features` and `degenerate`.
#'   With `features_only = TRUE`, a named numeric vector instead.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' mr <- multires_paga_features(g, resolutions = c(0.05, 0.5))
#' feats <- multires_paga_features(g, features_only = TRUE)
multires_paga_features <- function(graph,
                                   resolutions = c(0.05, 0.5),
                                   method = c("leiden", "louvain"),
                                   objective = c("cpm", "modularity"),
                                   threshold = 1.0,
                                   features_only = FALSE,
                                   seed = NULL) {
  method <- match.arg(method)
  objective <- match.arg(objective)

  n <- igraph::vcount(graph)
  m <- igraph::ecount(graph)

  # Partition-independent quantities, computed once
  deg <- igraph::degree(graph)
  local_clust <- igraph::transitivity(graph, type = "local")
  el <- igraph::as_edgelist(graph, names = FALSE)
  dominant_chain <- igraph::E(graph)$dominant_chain
  is_paired <- identical(igraph::graph_attr(graph, "chain_mode"), "paired") &&
    !is.null(dominant_chain)
  feat_names <- .paga_feature_names(is_paired)

  levels <- list()
  memberships <- list()

  for (i in seq_along(resolutions)) {
    res <- resolutions[i]
    comm <- detect_communities(graph, method = method, resolution = res,
                                objective = objective, seed = seed)
    k <- comm$n_communities
    degenerate <- .is_degenerate_partition(k, n)

    if (degenerate) {
      # No warning here. detect_communities() has already warned with the
      # diagnosis, via the shared .degenerate_partition_msg(), and the
      # consequence is on the returned level as `$degenerate`. Warning twice
      # per degenerate level is how a resolution sweep buries its own output.
      features <- stats::setNames(rep(NA_real_, length(feat_names)),
                                  feat_names)
      pg <- NULL
    } else {
      agg <- .paga_aggregate(graph, comm$membership, el = el)
      pg <- .build_paga_graph(graph, comm$membership, threshold = threshold,
                              agg = agg, deg = deg)
      comm_map <- agg$comm_map
      sizes <- as.numeric(agg$sizes)

      deg_within <- .community_degree_entropy(deg, comm_map, k)
      ok <- !is.na(local_clust)
      clust_sum <- numeric(k)
      if (any(ok)) {
        rs <- rowsum(local_clust[ok], comm_map[ok], reorder = TRUE)
        clust_sum[as.integer(rownames(rs))] <- rs[, 1]
      }
      clust_within <- clust_sum / tabulate(comm_map[ok], nbins = k)

      from_comm <- comm_map[el[, 1]]
      to_comm <- comm_map[el[, 2]]
      n_inter <- sum(from_comm != to_comm)
      pg_conn <- igraph::E(pg)$connectivity

      features <- c(
        n_communities = k,
        modularity = comm$modularity,
        community_size_entropy = shannon_entropy(sizes),
        community_size_gini = gini_coefficient(sizes),
        max_community_fraction = max(sizes) / n,
        paga_density = igraph::edge_density(pg),
        paga_mean_connectivity = if (length(pg_conn) > 0) mean(pg_conn) else 0,
        paga_max_connectivity = if (length(pg_conn) > 0) max(pg_conn) else 0,
        paga_n_edges = igraph::ecount(pg),
        inter_community_fraction = n_inter / max(m, 1),
        community_degree_entropy = mean(deg_within, na.rm = TRUE),
        mean_community_clustering = mean(clust_within, na.rm = TRUE)
      )

      if (is_paired) {
        features <- c(features, .compute_paired_chain_features(
          k, from_comm, to_comm, dominant_chain
        ))
      }
    }

    levels[[paste0("resolution_", res)]] <- list(
      communities = comm,
      paga_graph = pg,
      features = features,
      degenerate = degenerate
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

  if (features_only) {
    flat <- unlist(lapply(seq_along(resolutions), function(i) {
      f <- levels[[i]]$features
      stats::setNames(f, paste0("res", resolutions[i], "_", names(f)))
    }))
    n_res <- length(resolutions)
    if (n_res >= 2) {
      pr <- utils::combn(n_res, 2)
      lab <- paste0(resolutions[pr[1, ]], "_", resolutions[pr[2, ]])
      hc_m <- if (is.matrix(hc)) hc else matrix(c(1, hc, hc, 1), 2)
      ns_m <- if (is.matrix(ns)) ns else matrix(c(1, ns, ns, 1), 2)
      flat <- c(flat,
                stats::setNames(hc_m[t(pr)], paste0("ari_", lab)),
                stats::setNames(ns_m[t(pr)], paste0("nmi_", lab)))
    }
    return(flat)
  }

  result <- c(levels, list(
    hierarchical_consistency = hc,
    resolution_stability = ns
  ))
  class(result) <- "immNephila_multires"
  result
}


#' @exportS3Method print immNephila_multires
print.immNephila_multires <- function(x, ...) {
  cat("immNephila Multi-Resolution PAGA Features\n")
  cat(strrep("-", 40), "\n")
  res_names <- grep("^resolution_[0-9]", names(x), value = TRUE)
  for (rn in res_names) {
    cat(rn, ": ", x[[rn]]$communities$n_communities, " communities",
        if (isTRUE(x[[rn]]$degenerate)) " (degenerate, features NA)",
        "\n", sep = "")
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
#' All three metrics are computed from the non-empty cells of the contingency
#' table, so the cost is O(n) per pair of partitions whatever the number of
#' communities.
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


#' Sparse contingency table of two partitions
#'
#' Returns only the non-empty cells. A dense table has K1 x K2 cells, but at
#' most n of them are non-zero.
#' @return List with `a`, `b` (cell row and column index), `nij` (cell count),
#'   `ni`, `nj` (margins) and `n`.
#' @noRd
.partition_cells <- function(m1, m2) {
  f1 <- match(m1, unique(m1))
  f2 <- match(m2, unique(m2))
  cells <- data.table::data.table(a = f1, b = f2)
  cells <- cells[, .N, by = c("a", "b")]
  list(a = cells$a, b = cells$b, nij = as.numeric(cells$N),
       ni = as.numeric(tabulate(f1)), nj = as.numeric(tabulate(f2)),
       n = length(m1))
}


#' Adjusted Rand Index
#' @noRd
.adjusted_rand_index <- function(m1, m2) {
  ct <- .partition_cells(m1, m2)
  a <- sum(choose(ct$nij, 2))
  b <- sum(choose(ct$ni, 2))
  c <- sum(choose(ct$nj, 2))
  d <- choose(ct$n, 2)
  expected <- b * c / d
  max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}


#' Normalized Mutual Information
#' @noRd
.normalized_mutual_info <- function(m1, m2) {
  ct <- .partition_cells(m1, m2)
  p_ij <- ct$nij / ct$n
  p_i <- ct$ni / ct$n
  p_j <- ct$nj / ct$n

  mi <- sum(p_ij * log2(p_ij / (p_i[ct$a] * p_j[ct$b])))
  h1 <- -sum(p_i * log2(p_i))
  h2 <- -sum(p_j * log2(p_j))

  if (h1 + h2 == 0) return(1)
  2 * mi / (h1 + h2)
}


#' Variation of Information
#' @noRd
.variation_of_information <- function(m1, m2) {
  ct <- .partition_cells(m1, m2)
  p_ij <- ct$nij / ct$n
  p_i <- ct$ni / ct$n
  p_j <- ct$nj / ct$n

  -sum(p_ij * log2(p_ij / p_i[ct$a])) - sum(p_ij * log2(p_ij / p_j[ct$b]))
}


#' Compute paired-chain features for PAGA
#'
#' Per-community features quantifying alpha vs beta chain dominance.
#'
#' @param k Number of communities.
#' @param from_comm Community index (1..k) of edge source nodes.
#' @param to_comm Community index (1..k) of edge target nodes.
#' @param dominant_chain Character vector of dominant chain per edge.
#' @return Named numeric vector of paired-chain features.
#' @noRd
.compute_paired_chain_features <- function(k, from_comm, to_comm,
                                            dominant_chain) {
  # Per-community alpha fraction of intra-community edges. Communities with
  # no internal edge stay NA.
  alpha_fracs <- rep(NA_real_, k)
  intra <- which(from_comm == to_comm)
  if (length(intra) > 0) {
    is_alpha <- as.numeric(dominant_chain[intra] == "alpha")
    rs <- rowsum(is_alpha, from_comm[intra], reorder = TRUE)
    idx <- as.integer(rownames(rs))
    alpha_fracs[idx] <- rs[, 1] / tabulate(from_comm[intra], nbins = k)[idx]
  }

  # Global alpha fraction
  global_alpha_frac <- mean(dominant_chain == "alpha", na.rm = TRUE)

  # Chain dominance entropy: Shannon entropy of (alpha_frac, 1 - alpha_frac)
  # per community, then average. Communities without internal edges count 0.
  plogp <- function(p) ifelse(p > 0, p * log2(p), 0)
  chain_entropies <- -(plogp(alpha_fracs) + plogp(1 - alpha_fracs))
  chain_entropies[is.na(alpha_fracs)] <- 0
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
#' @param resolution Resolution parameter. `NULL` (default) selects 0.05 for
#'   CPM and 1.0 for modularity; see [detect_communities()] for why the
#'   default has to depend on the objective.
#' @param objective Leiden objective.
#' @param seed Optional integer seed passed to [detect_communities()].
#'
#' @return Scalar ARI value comparing alpha-edge and beta-edge partitions.
#' @export
chain_partition_consistency <- function(graph,
                                        method = c("leiden", "louvain"),
                                        resolution = NULL,
                                        objective = c("cpm", "modularity"),
                                        seed = NULL) {
  method <- match.arg(method)
  objective <- match.arg(objective)
  if (is.null(resolution)) {
    resolution <- if (objective == "cpm") 0.05 else 1.0
  }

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
                                    objective = objective, seed = seed)
  comm_beta  <- detect_communities(g_beta, method = method,
                                    resolution = resolution,
                                    objective = objective, seed = seed)

  .adjusted_rand_index(comm_alpha$membership, comm_beta$membership)
}
