# tests/testthat/test-scaling_transport.R
#
# Community-level cost, truncated sparse cost (Rcpp), the batched Sinkhorn
# solver, and the bookkeeping of unmatched mass.

# Random sparse graph with several components and similarity weights
make_sparse_graph <- function(n = 300, m = 450, seed = 1) {
  set.seed(seed)
  g <- igraph::sample_gnm(n, m)
  igraph::E(g)$weight <- runif(igraph::ecount(g), 0.7, 1)
  igraph::V(g)$name <- paste0("v", seq_len(n))
  g
}

random_dist <- function(n, seed, frac = 0.3) {
  set.seed(seed)
  x <- numeric(n)
  on <- sample.int(n, ceiling(frac * n))
  x[on] <- rexp(length(on))
  x / sum(x)
}

# --------------------------------------------------------------------------
# Truncated shortest paths (Rcpp)
# --------------------------------------------------------------------------

test_that("truncated cost equals pmin(all-pairs distance, r)", {
  g <- make_sparse_graph()
  full <- igraph::distances(g, weights = 1 / igraph::E(g)$weight)
  for (r in c(1.2, 2.5, 4)) {
    tc <- compute_graph_distances(g, max_dist = r, sparse = TRUE)
    expect_equal(as.matrix(tc), pmin(full, r), ignore_attr = TRUE)
    # Same thing through the dense path
    expect_equal(compute_graph_distances(g, max_dist = r), pmin(full, r),
                 ignore_attr = TRUE)
  }
})

test_that("truncated cost matches on the bundled reference graph", {
  data(nephila_example)
  rg <- build_reference_graph(nephila_example, threshold = 0.15,
                              filter_v = FALSE, verbose = FALSE)
  full <- igraph::distances(rg, weights = 1 / igraph::E(rg)$weight)
  # The bundled reference is subcritical (0.57% of pairs share a
  # component), so the low-connectivity warning is expected.
  expect_warning(tc <- compute_graph_distances(rg, max_dist = 3,
                                               sparse = TRUE),
                 "share a component")
  expect_equal(as.matrix(tc), pmin(full, 3), ignore_attr = TRUE)
  # Only a small share of the n^2 pairs is stored
  expect_lt(length(tc$D@x), 0.05 * igraph::vcount(rg)^2)
})

test_that("truncated cost is identical for one and several threads", {
  g <- make_sparse_graph(n = 500, m = 900, seed = 3)
  a <- compute_graph_distances(g, max_dist = 3, sparse = TRUE, n_threads = 1)
  b <- compute_graph_distances(g, max_dist = 3, sparse = TRUE, n_threads = 2)
  expect_equal(a$D, b$D)
})

test_that("truncated cost handles unweighted graphs and parallel edges", {
  g <- igraph::make_graph(edges = c(1, 2, 1, 2, 2, 3, 3, 4), directed = FALSE)
  tc <- compute_graph_distances(g, max_dist = 2.5, sparse = TRUE)
  expect_equal(as.matrix(tc),
               pmin(igraph::distances(g, weights = NA), 2.5),
               ignore_attr = TRUE)
})

test_that("truncated cost stops before exceeding the memory limit", {
  g <- make_sparse_graph()
  withr::local_options(immNephila.max_dense_gb = 1e-7)
  expect_error(compute_graph_distances(g, max_dist = 4, sparse = TRUE),
               "smaller `max_dist`")
})

test_that("dense cost stops before exceeding the memory limit", {
  g <- make_sparse_graph()
  withr::local_options(immNephila.max_dense_gb = 1e-7)
  expect_error(compute_graph_distances(g), "coarse = TRUE")
})

# --------------------------------------------------------------------------
# Community-level cost
# --------------------------------------------------------------------------

test_that("coarse cost is the shortest path over the contracted graph", {
  # Path 1-2-3-4-5-6, communities {1,2} {3,4} {5,6}
  g <- igraph::make_graph(edges = c(1, 2, 2, 3, 3, 4, 4, 5, 5, 6),
                          directed = FALSE)
  igraph::E(g)$weight <- c(1, 0.5, 1, 0.25, 1)
  mem <- c(10, 10, 20, 20, 30, 30)
  cm <- compute_graph_distances(g, coarse = TRUE, membership = mem)

  expect_equal(dim(cm), c(3L, 3L))
  expect_equal(rownames(cm), c("10", "20", "30"))
  # Lengths are 1 / weight: 10-20 via edge 2-3 (2), 20-30 via edge 4-5 (4)
  expect_equal(unname(cm["10", "20"]), 2)
  expect_equal(unname(cm["20", "30"]), 4)
  expect_equal(unname(cm["10", "30"]), 6)
  expect_equal(unname(diag(cm)), c(0, 0, 0))
})

test_that("coarse cost uses the shortest of several edges between communities", {
  g <- igraph::make_graph(edges = c(1, 3, 2, 4), directed = FALSE)
  igraph::E(g)$weight <- c(0.5, 1)
  cm <- compute_graph_distances(g, coarse = TRUE, membership = c(1, 1, 2, 2))
  expect_equal(unname(cm[1, 2]), 1)
})

test_that("coarse cost is a lower bound on node-level geodesics", {
  g <- make_sparse_graph(n = 200, m = 320, seed = 5)
  comm <- detect_communities(g, resolution = 0.05, seed = 1)
  mem <- comm$membership
  fine <- compute_graph_distances(g, max_dist = 50)
  coarse <- compute_graph_distances(g, coarse = TRUE, membership = mem,
                                    max_dist = 50)
  ids <- as.character(mem)
  expect_true(all(coarse[cbind(ids[row(fine)], ids[col(fine)])] <=
                    as.vector(fine) + 1e-9))
})

test_that("coarse cost lines up with community-level distributions", {
  data(nephila_example)
  rg <- build_reference_graph(nephila_example, threshold = 0.15,
                              filter_v = FALSE, verbose = FALSE)
  comm <- detect_communities(rg, resolution = 0.05, seed = 1)
  cm <- suppressWarnings(
    compute_graph_distances(rg, coarse = TRUE,
                            membership = comm$membership)
  )
  s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
  d1 <- map_repertoire_distribution(s1, rg, membership = comm$membership)
  d2 <- map_repertoire_distribution(s2, rg, membership = comm$membership)

  expect_equal(names(d1), rownames(cm))
  res <- repertoire_wasserstein(d1, d2, cm, epsilon = NULL)
  expect_true(res$converged)
  expect_gt(res$distance, 0)
})

# --------------------------------------------------------------------------
# Solver: dense vs truncated operator, dual objective, divergence
# --------------------------------------------------------------------------

test_that("sparse-kernel Sinkhorn matches the dense solver on the same cost", {
  g <- make_sparse_graph()
  n <- igraph::vcount(g)
  r <- 3
  tc <- compute_graph_distances(g, max_dist = r, sparse = TRUE)
  dense <- compute_graph_distances(g, max_dist = r)
  a <- random_dist(n, 11)
  b <- random_dist(n, 12)

  for (debias in c(TRUE, FALSE)) {
    rs <- repertoire_wasserstein(a, b, tc, epsilon = 0.3, debias = debias,
                                 tol = 1e-10, max_iter = 20000)
    rd <- repertoire_wasserstein(a, b, dense, epsilon = 0.3, debias = debias,
                                 tol = 1e-10, max_iter = 20000)
    expect_true(rs$converged && rd$converged)
    expect_equal(rs$distance, rd$distance, tolerance = 1e-6)
    expect_equal(rs$transport_cost, rd$transport_cost, tolerance = 1e-6)
  }
})

test_that("sparse plan equals the dense plan entry by entry", {
  g <- make_sparse_graph(n = 120, m = 170, seed = 7)
  n <- igraph::vcount(g)
  tc <- compute_graph_distances(g, max_dist = 3, sparse = TRUE)
  dense <- compute_graph_distances(g, max_dist = 3)
  a <- random_dist(n, 21)
  b <- random_dist(n, 22)
  ps <- repertoire_wasserstein(a, b, tc, epsilon = 0.3, return_plan = TRUE,
                               tol = 1e-11, max_iter = 20000)$plan
  pd <- repertoire_wasserstein(a, b, dense, epsilon = 0.3, return_plan = TRUE,
                               tol = 1e-11, max_iter = 20000)$plan

  expect_s3_class(ps, "immNephila_sparse_plan")
  expect_equal(as.matrix(ps), pd, tolerance = 1e-7, ignore_attr = TRUE)
  expect_equal(unname(immNephila:::.plan_stats(ps)),
               unname(immNephila:::.plan_stats(pd)), tolerance = 1e-6)
  set.seed(1)
  i <- sample.int(n, 200, replace = TRUE)
  j <- sample.int(n, 200, replace = TRUE)
  expect_equal(immNephila:::.plan_lookup(ps, i, j), pd[cbind(i, j)],
               tolerance = 1e-7)
})

test_that("dual objective equals transport cost plus epsilon times KL", {
  cost <- as.matrix(dist(cbind(c(0, 1, 2.5, 4, 4.5), c(0, 2, 1, 3, 0))))
  a <- c(0.4, 0.3, 0.2, 0.1, 0)
  b <- c(0.1, 0.1, 0.2, 0.3, 0.3)
  eps <- 0.5
  op <- immNephila:::.as_ot_kernel(cost, eps)
  res <- immNephila:::.sinkhorn_solve(op, cbind(a), cbind(b), tol = 1e-12,
                                      max_iter = 50000)
  P <- (res$U[, 1] * op$K) * rep(res$V[, 1], each = 5)
  ref <- outer(a, b)
  nz <- P > 0 & ref > 0
  kl <- sum(P[nz] * log(P[nz] / ref[nz]))

  expect_equal(as.numeric(rowSums(P)), a, tolerance = 1e-9)
  expect_equal(as.numeric(colSums(P)), b, tolerance = 1e-9)
  expect_equal(unname(res$cost), sum(P * cost), tolerance = 1e-9)
  expect_equal(unname(res$dual), sum(P * cost) + eps * kl, tolerance = 1e-8)
})

test_that("Sinkhorn divergence is zero on identical inputs and positive otherwise", {
  cost <- as.matrix(dist(seq(0, 5, length.out = 12)))
  a <- random_dist(12, 31, frac = 1)
  b <- random_dist(12, 32, frac = 1)
  for (eps in c(0.25, 0.5, 2)) {
    self <- repertoire_wasserstein(a, a, cost, epsilon = eps)
    expect_equal(self$distance, 0)
    expect_true(self$converged)
    # A tiny perturbation gives a tiny, non-negative divergence: no clamp
    # hides a jump at a = b
    a2 <- a + c(1e-4, -1e-4, rep(0, 10))
    near <- repertoire_wasserstein(a, a2, cost, epsilon = eps, tol = 1e-12,
                                   max_iter = 50000)$distance
    expect_gte(near, 0)
    expect_lt(near, 1e-4)
    far <- repertoire_wasserstein(a, b, cost, epsilon = eps,
                                  max_iter = 50000)$distance
    expect_gt(far, 0)
    expect_equal(far,
                 repertoire_wasserstein(b, a, cost, epsilon = eps,
                                        max_iter = 50000)$distance,
                 tolerance = 1e-5)
  }
})

test_that("negative mass is rejected", {
  cost <- matrix(c(0, 1, 1, 0), 2)
  expect_error(repertoire_wasserstein(c(1.001, -0.001), c(0.5, 0.5), cost),
               "non-negative")
})

test_that("symmetric self solver agrees with the general solver", {
  cost <- as.matrix(dist(seq(0, 5, length.out = 12)))
  A <- cbind(random_dist(12, 41, 0.8), random_dist(12, 42, 0.5))
  op <- immNephila:::.as_ot_kernel(cost, 0.4)
  fast <- immNephila:::.sinkhorn_self(op, A, tol = 1e-12,
                                      max_iter = 50000)$dual
  slow <- immNephila:::.sinkhorn_solve(op, A, A, tol = 1e-12,
                                       max_iter = 50000)$dual
  expect_equal(as.numeric(fast), as.numeric(slow), tolerance = 1e-8)
})

test_that("debias defaults to TRUE everywhere", {
  expect_true(formals(repertoire_wasserstein)$debias)
  expect_true(formals(cohort_ot_matrix)$debias)
  expect_true(formals(longitudinal_transport)$debias)
  expect_true(formals(depth_sensitivity)$debias)
})

test_that("epsilon that underflows the kernel is an error, not a silent cap", {
  cost <- matrix(c(0, 9, 9, 0), 2)
  expect_error(repertoire_wasserstein(c(1, 0), c(0, 1), cost, epsilon = 0.01),
               "underflows")
  res <- repertoire_wasserstein(c(1, 0), c(0, 1), cost, epsilon = NULL)
  expect_true(res$converged)
  expect_equal(res$transport_cost, 9, tolerance = 1e-6)
})

test_that("non-convergence is reported", {
  cost <- as.matrix(dist(seq(0, 6, length.out = 30)))
  a <- random_dist(30, 51, 0.9)
  b <- random_dist(30, 52, 0.9)
  expect_warning(
    res <- repertoire_wasserstein(a, b, cost, epsilon = 0.02, max_iter = 5),
    "did not converge"
  )
  expect_false(res$converged)
})

# --------------------------------------------------------------------------
# Cohort matrix: batched solve equals pair-by-pair
# --------------------------------------------------------------------------

test_that("cohort_ot_matrix equals pairwise repertoire_wasserstein", {
  g <- make_sparse_graph(n = 150, m = 230, seed = 9)
  n <- igraph::vcount(g)
  dists <- lapply(1:5, function(k) random_dist(n, 60 + k))
  names(dists) <- paste0("s", 1:5)

  for (cost in list(compute_graph_distances(g, max_dist = 3),
                    compute_graph_distances(g, max_dist = 3, sparse = TRUE))) {
    for (debias in c(TRUE, FALSE)) {
      co <- as.matrix(cohort_ot_matrix(dists, cost, epsilon = 0.3,
                                       debias = debias, batch_size = 3,
                                       tol = 1e-10, max_iter = 20000))
      for (pr in list(c(1, 2), c(2, 5), c(3, 4))) {
        one <- repertoire_wasserstein(dists[[pr[1]]], dists[[pr[2]]], cost,
                                      epsilon = 0.3, debias = debias,
                                      tol = 1e-10, max_iter = 20000)$distance
        expect_equal(co[pr[1], pr[2]], one, tolerance = 1e-6)
      }
      expect_equal(co, t(co))
      expect_equal(rownames(co), names(dists))
    }
  }
})

# --------------------------------------------------------------------------
# Longitudinal transport and features on a sparse plan
# --------------------------------------------------------------------------

test_that("longitudinal_transport on a truncated cost matches the dense result", {
  g <- make_sparse_graph(n = 120, m = 170, seed = 7)
  n <- igraph::vcount(g)
  r <- 3
  tc <- compute_graph_distances(g, max_dist = r, sparse = TRUE)
  dense <- compute_graph_distances(g, max_dist = r)
  a <- random_dist(n, 71)
  b <- random_dist(n, 72)

  ls <- longitudinal_transport(a, b, tc, epsilon = 0.3, tol = 1e-11,
                               max_iter = 20000)
  # Dense equivalent of the sparse default: short range = every pair below r
  ld <- longitudinal_transport(a, b, dense, epsilon = 0.3, tol = 1e-11,
                               max_iter = 20000,
                               short_range_threshold = r - 1e-9)

  expect_equal(ls$total_cost, ld$total_cost, tolerance = 1e-6)
  expect_equal(ls$persistent, ld$persistent, tolerance = 1e-6)
  expect_equal(ls$short_range, ld$short_range, tolerance = 1e-6)
  expect_equal(ls$long_range, ld$long_range, tolerance = 1e-6)
  expect_equal(ls$persistent + ls$short_range + ls$long_range, 1,
               tolerance = 1e-6)

  mem <- rep(1:6, length.out = n)
  expect_equal(transport_features(ls, membership = mem),
               transport_features(ld, membership = mem), tolerance = 1e-5)
})

# --------------------------------------------------------------------------
# Unmatched mass
# --------------------------------------------------------------------------

test_that("map_repertoire_distribution reports unmatched rows and mass", {
  vd <- data.frame(name = c("1", "2", "3"),
                   cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"))
  ref <- igraph::graph_from_data_frame(
    data.frame(from = c("1", "2"), to = c("2", "3")),
    directed = FALSE, vertices = vd
  )
  patient <- data.frame(cdr3_aa = c("CASSAA", "CASSAB", "CASSZZ", "CASSYY"),
                        count = c(50, 30, 15, 5))

  d <- suppressWarnings(
    map_repertoire_distribution(patient, ref, count_col = "count")
  )
  expect_equal(attr(d, "frac_unmatched"), 0.5)
  expect_equal(attr(d, "mass_unmatched"), 0.2)
  expect_equal(attr(d, "n_matched"), 2L)
  expect_equal(unmatched_mass(d), 0.2)
  expect_equal(unmatched_mass(d, "rows"), 0.5)
  expect_equal(unmatched_mass(list(a = d, b = d)), c(a = 0.2, b = 0.2))
  # The distribution itself is unchanged: renormalised over matched clones
  expect_equal(as.numeric(d), c(50, 30, 0) / 80)

  # Community aggregation keeps the bookkeeping
  dc <- suppressWarnings(
    map_repertoire_distribution(patient, ref, count_col = "count",
                                membership = c(1, 1, 2))
  )
  expect_equal(unmatched_mass(dc), 0.2)
  expect_equal(as.numeric(dc), c(1, 0))

  expect_error(unmatched_mass(c(0.5, 0.5)), "map_repertoire_distribution")
})

test_that("map_repertoire_distribution sums repeated sequences", {
  vd <- data.frame(name = c("1", "2"), cdr3_aa = c("CASSAA", "CASSAB"))
  ref <- igraph::graph_from_data_frame(data.frame(from = "1", to = "2"),
                                       directed = FALSE, vertices = vd)
  patient <- data.frame(cdr3_aa = c("CASSAB", "CASSAA", "CASSAB"),
                        count = c(1, 2, 3))
  d <- map_repertoire_distribution(patient, ref, count_col = "count",
                                   normalize = FALSE)
  expect_equal(as.numeric(d), c(2, 4))
  expect_equal(unmatched_mass(d), 0)
})

# --------------------------------------------------------------------------
# Guards on the remaining all-pairs paths
# --------------------------------------------------------------------------

test_that("stringdist fallback refuses large blocks instead of going all-pairs", {
  seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSFGR", "CASSYGQ")
  # Make the immApex engine fail so the fallback path is taken
  testthat::local_mocked_bindings(
    buildNetwork = function(...) stop("engine unavailable"),
    .package = "immApex"
  )
  small <- immNephila:::.compute_edges_immapex(seqs, threshold = 1,
                                               method = "levenshtein")
  expect_gt(nrow(small), 0)

  withr::local_options(immNephila.max_stringdist_block = 3)
  expect_error(
    immNephila:::.compute_edges_immapex(seqs, threshold = 1,
                                        method = "levenshtein"),
    "all-pairs"
  )
})

test_that("plot_transport works for dense and sparse plans and caps nodes", {
  g <- make_sparse_graph(n = 120, m = 170, seed = 7)
  n <- igraph::vcount(g)
  a <- random_dist(n, 81)
  b <- random_dist(n, 82)
  dense <- compute_graph_distances(g, max_dist = 3)
  tc <- compute_graph_distances(g, max_dist = 3, sparse = TRUE)

  ld <- longitudinal_transport(a, b, dense, epsilon = 0.5)
  ls <- longitudinal_transport(a, b, tc, epsilon = 0.5)
  expect_s3_class(plot_transport(ld, ref_graph = g), "ggplot")
  expect_s3_class(plot_transport(ls, ref_graph = g), "ggplot")
  expect_warning(plot_transport(ls, ref_graph = g, max_nodes = 10),
                 "max_nodes")
  expect_output(print(ls$plan), "sparse transport plan")
  expect_output(print(tc), "truncated cost")
})

test_that("epsilon defaults to 5% of the median cost and is reported", {
  for (f in list(repertoire_wasserstein, cohort_ot_matrix,
                 longitudinal_transport, depth_sensitivity)) {
    expect_null(formals(f)$epsilon)
  }
  cost <- as.matrix(dist(c(0, 2, 4, 10)))
  a <- c(0.4, 0.3, 0.2, 0.1)
  b <- rev(a)
  res <- repertoire_wasserstein(a, b, cost)
  expect_equal(res$epsilon, 0.05 * median(cost[cost > 0]))
  expect_true(res$converged)
  co <- cohort_ot_matrix(list(x = a, y = b), cost)
  expect_equal(attr(co, "epsilon"), res$epsilon)
  expect_equal(as.numeric(co), res$distance, tolerance = 1e-5)
})
