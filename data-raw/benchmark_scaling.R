# Scaling benchmark for the 100,000+ clone code paths.
#
#   Rscript data-raw/benchmark_scaling.R                 # 13k, 37k, 100k nodes
#   Rscript data-raw/benchmark_scaling.R 13422 37300     # chosen sizes
#
# Graphs are synthetic but shaped like TCR similarity networks: many small
# dense clusters with heavy-tailed sizes, a few inter-cluster edges, and
# similarity weights in (0.85, 1]. Edge counts follow the Sigdel samples
# (13,422 nodes / 149,885 edges and 37,300 nodes / 1,042,442 edges).
#
# Time is wall-clock from system.time(). Memory is the peak R heap over the
# call from gc(), which covers R, Matrix and Rcpp-returned objects but not
# transient allocations inside igraph or the C++ kernel.

suppressMessages({
  if (requireNamespace("devtools", quietly = TRUE) &&
      file.exists("DESCRIPTION")) {
    devtools::load_all(".", quiet = TRUE)
  } else {
    library(immNephila)
  }
})

args <- as.numeric(commandArgs(trailingOnly = TRUE))
sizes <- if (length(args)) args else c(13422, 37300, 100000)
n_threads <- max(1L, min(8L, parallel::detectCores() - 1L))

# Edge target: mean degree grows with n in the real samples
edges_for <- function(n) round(n * approx(c(13422, 37300, 100000),
                                          c(11.2, 27.9, 30), n, rule = 2)$y)

make_tcr_like <- function(n, m, seed = 1) {
  set.seed(seed)
  # Heavy-tailed cluster sizes
  sizes <- integer(0)
  while (sum(sizes) < n) {
    sizes <- c(sizes, pmin(2000L, ceiling(rexp(1000, 1 / 4)^1.6)))
  }
  sizes <- sizes[cumsum(sizes) <= n]
  sizes <- c(sizes, n - sum(sizes))
  sizes <- sizes[sizes > 0]
  comm <- rep(seq_along(sizes), sizes)
  starts <- cumsum(c(0L, sizes[-length(sizes)]))

  # 95% of edges inside clusters, drawn in proportion to the possible pairs
  pairs_in <- sizes * (sizes - 1) / 2
  m_in <- round(0.95 * m)
  per <- pmin(pairs_in, round(m_in * pairs_in / sum(pairs_in)))
  intra <- lapply(which(per > 0), function(k) {
    s <- sizes[k]
    idx <- sample.int(s * (s - 1) / 2, per[k])
    # Unrank a pair index of the strict upper triangle
    j <- ceiling((1 + sqrt(1 + 8 * idx)) / 2)
    i <- idx - (j - 1) * (j - 2) / 2
    cbind(starts[k] + i, starts[k] + j)
  })
  intra <- do.call(rbind, intra)
  m_out <- m - nrow(intra)
  inter <- cbind(sample.int(n, m_out, TRUE), sample.int(n, m_out, TRUE))
  inter <- inter[inter[, 1] != inter[, 2], , drop = FALSE]
  el <- unique(rbind(intra, t(apply(inter, 1, sort))))

  g <- igraph::make_empty_graph(n, directed = FALSE)
  g <- igraph::add_edges(g, as.vector(t(el)))
  igraph::E(g)$weight <- runif(igraph::ecount(g), 0.85, 1)
  igraph::V(g)$name <- paste0("c", seq_len(n))
  g
}

timed <- function(label, expr) {
  invisible(gc(reset = TRUE))
  t <- system.time(val <- force(expr))[["elapsed"]]
  g_tab <- gc()
  mem <- sum(g_tab[, which(colnames(g_tab) == "max used") + 1L])  # peak Mb
  cat(sprintf("  %-46s %8.2f s  %8.0f MB peak\n", label, t, mem))
  invisible(val)
}

random_dist <- function(n, seed) {
  set.seed(seed)
  x <- numeric(n)
  on <- sample.int(n, ceiling(0.3 * n))
  x[on] <- rexp(length(on))
  x / sum(x)
}

for (n in sizes) {
  m <- edges_for(n)
  g <- make_tcr_like(n, m)
  cat(sprintf("\n== %s nodes, %s edges ==\n",
              format(igraph::vcount(g), big.mark = ","),
              format(igraph::ecount(g), big.mark = ",")))

  feats <- timed("multires_paga_features (res 0.05, 0.5)",
                 multires_paga_features(g, features_only = TRUE, seed = 1))
  cat(sprintf("    K = %d and %d; %d features\n",
              as.integer(feats[["res0.05_n_communities"]]),
              as.integer(feats[["res0.5_n_communities"]]), length(feats)))

  timed("summarize_network (all metrics)", summarize_network(g))
  timed("class_diversity on graph similarity",
        class_diversity(rpois(n, 2) + 1, similarity = g))

  comm <- timed("detect_communities (res 0.05)",
                detect_communities(g, resolution = 0.05, seed = 1))
  k <- comm$n_communities
  a <- random_dist(n, 1)
  b <- random_dist(n, 2)

  # --- Community-level transport
  if (8 * k^2 * 3 / 2^30 <= getOption("immNephila.max_dense_gb", 4)) {
    cm <- timed(sprintf("coarse cost (K = %d)", k),
                compute_graph_distances(g, coarse = TRUE,
                                        membership = comm$membership,
                                        max_dist = 10))
    ids <- match(comm$membership, sort(unique(comm$membership)))
    ca <- as.numeric(rowsum(a, ids))
    cb <- as.numeric(rowsum(b, ids))
    res <- timed("community-level Sinkhorn divergence",
                 repertoire_wasserstein(ca, cb, cm, epsilon = NULL))
    cat(sprintf("    iterations %d, converged %s, S = %.4f\n",
                res$iterations, res$converged, res$distance))
  } else {
    cat(sprintf("  coarse cost skipped: K = %d needs %.1f GB dense\n",
                k, 8 * k^2 * 3 / 2^30))
  }

  # --- Node-level transport on a truncated cost
  tc <- timed(sprintf("truncated cost, max_dist 2.5, %d threads", n_threads),
              compute_graph_distances(g, max_dist = 2.5, sparse = TRUE,
                                      n_threads = n_threads))
  cat(sprintf("    near pairs %s (mean ball %.0f nodes)\n",
              format(length(tc$D@x), big.mark = ","),
              2 * length(tc$D@x) / n))
  res <- timed("node-level Sinkhorn divergence",
               repertoire_wasserstein(a, b, tc, epsilon = NULL))
  cat(sprintf("    iterations %d, converged %s, S = %.4f\n",
              res$iterations, res$converged, res$distance))
}
