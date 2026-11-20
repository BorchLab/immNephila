#' Compute graph-based distance matrix
#'
#' Compute the cost for optimal transport from graph shortest paths. Edge
#' length is `1 / weight`, so more similar clonotypes are closer. Unweighted
#' graphs use length 1 per edge.
#'
#' @section Scaling:
#' A dense cost needs \eqn{8n^2} bytes, which is 80 GB at 100,000 nodes, and
#' all-pairs shortest paths to fill it. Two options avoid that.
#'
#' * `coarse = TRUE` contracts each community to one node and returns a K x K
#'   cost. The length of an edge between two communities is the shortest fine
#'   edge joining them, so the result ignores travel inside a community and is
#'   a lower bound on the node-level geodesic. Pair it with
#'   `map_repertoire_distribution(membership = )`.
#' * `sparse = TRUE` with a finite `max_dist` keeps node resolution. The cost
#'   is \eqn{c_{ij} = \min(d_{ij}, r)} with \eqn{r} = `max_dist`, which is
#'   still a metric. Every pair farther apart than \eqn{r}, including every
#'   pair in different components, costs exactly \eqn{r}, so only the pairs
#'   with \eqn{d_{ij} < r} are stored. They are found by a bounded Dijkstra
#'   from each node (compiled, multi-threaded when OpenMP is available) that
#'   never explores past \eqn{r}. Memory is about 12 bytes per stored pair.
#'
#' The dense path stops before allocating more than
#' `getOption("immNephila.max_dense_gb", 4)`. The sparse path estimates the
#' number of stored pairs from a sample of nodes first and stops on the same
#' limit.
#'
#' @param ref_graph Reference graph or PAGA graph.
#' @param method Distance method. Only `"shortest_path"` is implemented.
#'   `"diffusion"` is an error: earlier versions accepted it and silently
#'   returned shortest paths.
#' @param coarse If TRUE, compute the cost between communities.
#' @param membership Community assignments (required if `coarse = TRUE`).
#' @param max_dist Maximum distance; farther pairs set to this value. With
#'   `max_dist = Inf`, pairs in different components get twice the largest
#'   finite distance.
#' @param sparse If TRUE, return a truncated sparse cost (class
#'   `"immNephila_truncated_cost"`). Requires a finite `max_dist`. If FALSE
#'   (default), return a dense base matrix.
#' @param n_threads Threads for the sparse path. Defaults to
#'   `getOption("immNephila.threads", 1)`. Uses OpenMP when the package was
#'   compiled with it and forked workers otherwise (not on Windows).
#'
#' @return A dense distance matrix, or an `"immNephila_truncated_cost"` object
#'   when `sparse = TRUE`. Both are accepted as `cost_matrix` by
#'   [repertoire_wasserstein()], [cohort_ot_matrix()],
#'   [longitudinal_transport()] and [depth_sensitivity()]. With
#'   `coarse = TRUE` rows and columns follow the sorted community ids.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' dm <- compute_graph_distances(g)
#' dim(dm)
#'
#' # Node-level cost that never forms an n x n matrix
#' tc <- compute_graph_distances(g, max_dist = 3, sparse = TRUE)
#' tc
#'
#' # Community-level cost
#' comm <- detect_communities(g, resolution = 0.5, seed = 1)
#' cm <- compute_graph_distances(g, coarse = TRUE, membership = comm$membership)
#' dim(cm)
compute_graph_distances <- function(ref_graph,
                                    method = c("shortest_path", "diffusion"),
                                    coarse = FALSE,
                                    membership = NULL,
                                    max_dist = Inf,
                                    sparse = FALSE,
                                    n_threads = getOption("immNephila.threads",
                                                          1L)) {
  if (!igraph::is_igraph(ref_graph)) {
    stop("`ref_graph` must be an igraph object.", call. = FALSE)
  }
  method <- match.arg(method)
  if (method == "diffusion") {
    stop("`method = \"diffusion\"` is not implemented. Earlier versions ",
         "returned shortest-path distances under this name. Use ",
         "`method = \"shortest_path\"`.", call. = FALSE)
  }
  if (!is.numeric(max_dist) || length(max_dist) != 1 || is.na(max_dist) ||
      max_dist <= 0) {
    stop("`max_dist` must be a single positive number.", call. = FALSE)
  }

  n <- igraph::vcount(ref_graph)
  el <- igraph::as_edgelist(ref_graph, names = FALSE)
  w <- igraph::E(ref_graph)$weight
  if (is.null(w)) {
    len <- rep(1, nrow(el))
  } else {
    if (any(!is.finite(w)) || any(w <= 0)) {
      stop("Edge weights must be positive similarities to be converted to ",
           "lengths (1 / weight).", call. = FALSE)
    }
    len <- 1 / w
  }
  labels <- igraph::V(ref_graph)$name

  if (coarse) {
    if (is.null(membership)) {
      stop("membership required when coarse = TRUE.", call. = FALSE)
    }
    if (length(membership) != n) {
      stop("membership length (", length(membership),
           ") must equal number of nodes (", n, ").", call. = FALSE)
    }
    comm_ids <- sort(unique(membership))
    comm_map <- match(membership, comm_ids)
    ci <- comm_map[el[, 1]]
    cj <- comm_map[el[, 2]]
    inter <- ci != cj
    # Shortest fine edge between each pair of communities
    ce <- data.table::data.table(a = pmin(ci[inter], cj[inter]),
                                 b = pmax(ci[inter], cj[inter]),
                                 len = len[inter])
    ce <- ce[, list(len = min(len)), by = c("a", "b")]
    el <- cbind(ce$a, ce$b)
    len <- ce$len
    n <- length(comm_ids)
    labels <- as.character(comm_ids)
  }

  if (sparse) {
    if (!is.finite(max_dist)) {
      stop("`sparse = TRUE` needs a finite `max_dist`. Pairs farther apart ",
           "than `max_dist` all share that cost, which is what makes the ",
           "cost sparse.", call. = FALSE)
    }
    return(.truncated_cost(n, el, len, radius = max_dist, labels = labels,
                           n_threads = n_threads))
  }

  .check_dense(n, n, what = "The dense cost matrix",
               hint = paste("Use `coarse = TRUE` with community memberships,",
                            "or `sparse = TRUE` with a finite `max_dist`."))
  g <- igraph::make_empty_graph(n, directed = FALSE)
  if (nrow(el) > 0) {
    g <- igraph::add_edges(g, as.vector(t(el)))
    dm <- igraph::distances(g, mode = "all", weights = len)
  } else {
    dm <- matrix(Inf, n, n)
    diag(dm) <- 0
  }

  if (is.finite(max_dist)) {
    dm[dm > max_dist] <- max_dist
  } else {
    finite <- dm[is.finite(dm)]
    far <- if (length(finite) > 0 && max(finite) > 0) max(finite) * 2 else 1
    dm[is.infinite(dm)] <- far
  }
  dimnames(dm) <- list(labels, labels)
  dm
}


#' Build a truncated sparse cost
#'
#' @param n Number of nodes.
#' @param el Two-column integer edge list (1-based).
#' @param len Edge lengths.
#' @param radius Truncation radius r.
#' @return Object of class `immNephila_truncated_cost`: a list with `D` (a
#'   symmetric sparse matrix of the distances below r, diagonal excluded),
#'   `radius`, `n` and `labels`.
#' @noRd
.truncated_cost <- function(n, el, len, radius, labels = NULL,
                            n_threads = 1L) {
  # CSR adjacency. Parallel edges are harmless to Dijkstra, so no dedup.
  from <- c(el[, 1], el[, 2])
  to <- c(el[, 2], el[, 1])
  ord <- order(from)
  p <- c(0L, cumsum(tabulate(from, nbins = n)))
  adj <- as.integer(to[ord] - 1L)
  lens <- as.numeric(c(len, len)[ord])
  n_threads <- max(1L, as.integer(n_threads))

  # Estimate the number of near pairs before committing memory
  n_probe <- min(n, 200L)
  # Evenly spaced probe nodes: deterministic and leaves the RNG untouched
  probe <- unique(round(seq(1, n, length.out = n_probe)))
  cnt <- .truncated_distances_cpp(p, adj, lens, n, radius,
                                  as.integer(probe - 1L), TRUE, n_threads)$count
  est_pairs <- mean(cnt) * n / 2
  est_gb <- est_pairs * 12 / 2^30
  limit <- getOption("immNephila.max_dense_gb", 4)
  if (est_pairs > .Machine$integer.max ||
      (is.finite(limit) && est_gb > limit)) {
    stop("A truncated cost with `max_dist = ", radius, "` would store about ",
         format(signif(est_pairs, 3), big.mark = ","), " near pairs (",
         format(signif(est_gb, 3)), " GB; mean ball of ",
         format(signif(mean(cnt), 3)), " nodes), above the limit of ", limit,
         " GB. Use a smaller `max_dist` or `coarse = TRUE`. Raise the limit ",
         "with options(immNephila.max_dense_gb = ).", call. = FALSE)
  }

  if (n_threads > 1L && !.has_openmp_cpp() && .Platform$OS.type == "unix" &&
      requireNamespace("parallel", quietly = TRUE)) {
    # No OpenMP in this build: fork over blocks of sources instead. Each
    # worker runs the same serial kernel on its block.
    blocks <- split(seq_len(n) - 1L,
                    cut(seq_len(n), min(n, n_threads * 4L), labels = FALSE))
    parts <- parallel::mclapply(blocks, function(src) {
      .truncated_distances_cpp(p, adj, lens, n, radius, src, FALSE, 1L)
    }, mc.cores = n_threads)
    res <- list(i = unlist(lapply(parts, `[[`, "i"), use.names = FALSE),
                j = unlist(lapply(parts, `[[`, "j"), use.names = FALSE),
                d = unlist(lapply(parts, `[[`, "d"), use.names = FALSE))
  } else {
    res <- .truncated_distances_cpp(p, adj, lens, n, radius,
                                    seq_len(n) - 1L, FALSE, n_threads)
  }
  D <- Matrix::sparseMatrix(i = res$i, j = res$j, x = res$d, dims = c(n, n),
                            symmetric = TRUE)
  structure(list(D = D, radius = radius, n = n, labels = labels),
            class = "immNephila_truncated_cost")
}


#' @exportS3Method print immNephila_truncated_cost
print.immNephila_truncated_cost <- function(x, ...) {
  nnz <- length(x$D@x)
  cat("immNephila truncated cost\n")
  cat(strrep("-", 30), "\n")
  cat("Nodes:", format(x$n, big.mark = ","), "\n")
  cat("Radius (cost of every far pair):", x$radius, "\n")
  cat("Near pairs stored:", format(nnz, big.mark = ","),
      sprintf("(%.3g%% of all pairs)\n",
              100 * nnz / max(x$n * (x$n - 1) / 2, 1)))
  invisible(x)
}

#' @exportS3Method dim immNephila_truncated_cost
dim.immNephila_truncated_cost <- function(x) c(x$n, x$n)

#' @exportS3Method as.matrix immNephila_truncated_cost
as.matrix.immNephila_truncated_cost <- function(x, ...) {
  .check_dense(x$n, x$n, what = "Densifying a truncated cost")
  m <- matrix(x$radius, x$n, x$n, dimnames = list(x$labels, x$labels))
  trip <- Matrix::summary(methods::as(x$D, "generalMatrix"))
  m[cbind(trip$i, trip$j)] <- trip$x
  diag(m) <- 0
  m
}
