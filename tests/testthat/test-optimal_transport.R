# tests/testthat/test-optimal_transport.R

# --------------------------------------------------------------------------
# Helpers: small manually-constructed graphs and distributions
# --------------------------------------------------------------------------

# 3-node path graph: 1 -- 2 -- 3 (shortest path distances known exactly)
make_path3 <- function() {
  igraph::make_graph(edges = c(1, 2, 2, 3), directed = FALSE)
}

# Cost matrix for 3-node path: d(1,2)=1, d(2,3)=1, d(1,3)=2
path3_cost <- function() {
  matrix(c(0, 1, 2,
            1, 0, 1,
            2, 1, 0), nrow = 3, byrow = TRUE)
}

# --------------------------------------------------------------------------
# compute_graph_distances()
# --------------------------------------------------------------------------

test_that("compute_graph_distances returns correct distances for path graph", {
  g <- make_path3()
  dm <- compute_graph_distances(g, sparse = FALSE)

  expect_true(is.matrix(dm))
  expect_equal(nrow(dm), 3)
  expect_equal(ncol(dm), 3)
  # Diagonal should be 0
  expect_equal(diag(dm), c(0, 0, 0))
  # d(1,2) = 1, d(2,3) = 1, d(1,3) = 2
  expect_equal(dm[1, 2], 1)
  expect_equal(dm[2, 3], 1)
  expect_equal(dm[1, 3], 2)
  # Symmetric
  expect_equal(dm, t(dm))
})

test_that("compute_graph_distances returns a dense base matrix by default", {
  g <- make_path3()
  dm <- compute_graph_distances(g)

  expect_true(is.matrix(dm))
  expect_false(inherits(dm, "Matrix"))
})

test_that("compute_graph_distances sparse = TRUE needs a finite max_dist", {
  g <- make_path3()
  expect_error(compute_graph_distances(g, sparse = TRUE), "finite `max_dist`")
  tc <- compute_graph_distances(g, max_dist = 1.5, sparse = TRUE)
  expect_s3_class(tc, "immNephila_truncated_cost")
  expect_equal(dim(tc), c(3L, 3L))
})

test_that("compute_graph_distances errors on the unimplemented diffusion method", {
  g <- make_path3()
  expect_error(compute_graph_distances(g, method = "diffusion"),
               "not implemented")
})

test_that("compute_graph_distances rejects non-positive weights", {
  g <- make_path3()
  igraph::E(g)$weight <- c(0.5, 0)
  expect_error(compute_graph_distances(g), "positive")
})

test_that("compute_graph_distances respects max_dist", {
  g <- make_path3()
  dm <- compute_graph_distances(g, max_dist = 1.5, sparse = FALSE)

  # d(1,3)=2 should be capped at 1.5
  expect_equal(dm[1, 3], 1.5)
  expect_equal(dm[3, 1], 1.5)
  # d(1,2)=1 should remain
  expect_equal(dm[1, 2], 1)
})

test_that("compute_graph_distances handles disconnected graph", {
  # Two isolated nodes + one edge
  g <- igraph::make_empty_graph(4, directed = FALSE)
  g <- igraph::add_edges(g, c(1, 2))
  # Only 1 of 6 pairs shares a component, so the low-connectivity warning
  # is expected here: that is what this fixture is for.
  expect_warning(dm <- compute_graph_distances(g, sparse = FALSE),
                 "share a component")

  expect_true(is.matrix(dm))
  # Disconnected nodes should have finite distance (replaced by max * 2)
  expect_true(all(is.finite(dm)))
  expect_true(dm[1, 3] > 0)
})

test_that("compute_graph_distances errors on non-igraph", {
  expect_error(compute_graph_distances("not a graph"),
               "must be an igraph object")
})

test_that("compute_graph_distances errors when coarse=TRUE without membership", {
  g <- make_path3()
  expect_error(compute_graph_distances(g, coarse = TRUE, membership = NULL),
               "membership required")
})

# --------------------------------------------------------------------------
# map_repertoire_distribution()
# --------------------------------------------------------------------------

test_that("map_repertoire_distribution creates valid probability distribution", {
  # Build a tiny reference graph with cdr3_aa vertex attribute
  seqs <- c("CASSAA", "CASSAB", "CASSAC")
  vd <- data.frame(
    name    = as.character(1:3),
    cdr3_aa = seqs,
    stringsAsFactors = FALSE
  )
  el <- data.frame(from = "1", to = "2", stringsAsFactors = FALSE)
  ref_g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)

  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAA", "CASSAB"),
    stringsAsFactors = FALSE
  )

  dist_vec <- map_repertoire_distribution(patient, ref_g)

  expect_true(is.numeric(dist_vec))
  expect_equal(length(dist_vec), 3)
  expect_equal(sum(dist_vec), 1.0, tolerance = 1e-10)
  # CASSAA has count 2, CASSAB has count 1, CASSAC has count 0
  expect_true(dist_vec[["CASSAA"]] > dist_vec[["CASSAB"]])
  expect_equal(dist_vec[["CASSAC"]], 0)
})

test_that("map_repertoire_distribution respects count_col", {
  seqs <- c("CASSAA", "CASSAB")
  vd <- data.frame(
    name    = as.character(1:2),
    cdr3_aa = seqs,
    stringsAsFactors = FALSE
  )
  el <- data.frame(from = "1", to = "2", stringsAsFactors = FALSE)
  ref_g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)

  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB"),
    freq = c(10, 30),
    stringsAsFactors = FALSE
  )

  dist_vec <- map_repertoire_distribution(patient, ref_g, count_col = "freq")

  expect_equal(sum(dist_vec), 1.0, tolerance = 1e-10)
  expect_equal(dist_vec[["CASSAA"]], 10 / 40, tolerance = 1e-10)
  expect_equal(dist_vec[["CASSAB"]], 30 / 40, tolerance = 1e-10)
})

test_that("map_repertoire_distribution aggregates to community level", {
  seqs <- c("CASSAA", "CASSAB", "CASSAC", "CASSAD")
  vd <- data.frame(
    name    = as.character(1:4),
    cdr3_aa = seqs,
    stringsAsFactors = FALSE
  )
  el <- data.frame(from = c("1", "3"), to = c("2", "4"),
                    stringsAsFactors = FALSE)
  ref_g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)

  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC", "CASSAD"),
    stringsAsFactors = FALSE
  )
  membership <- c(1, 1, 2, 2)

  dist_vec <- map_repertoire_distribution(patient, ref_g,
                                           membership = membership)

  expect_equal(length(dist_vec), 2)
  expect_equal(sum(dist_vec), 1.0, tolerance = 1e-10)
})

test_that("map_repertoire_distribution errors when no sequences match", {
  seqs <- c("CASSAA", "CASSAB")
  vd <- data.frame(
    name    = as.character(1:2),
    cdr3_aa = seqs,
    stringsAsFactors = FALSE
  )
  el <- data.frame(from = "1", to = "2", stringsAsFactors = FALSE)
  ref_g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)

  patient <- data.frame(cdr3_aa = c("XYZXYZ", "ABCABC"),
                         stringsAsFactors = FALSE)

  expect_error(map_repertoire_distribution(patient, ref_g),
               "No patient sequences found")
})

test_that("map_repertoire_distribution errors on non-igraph", {
  expect_error(map_repertoire_distribution(data.frame(cdr3_aa = "X"),
                                            "not a graph"),
               "must be an igraph object")
})

# --------------------------------------------------------------------------
# repertoire_wasserstein()
# --------------------------------------------------------------------------

test_that("repertoire_wasserstein self-distance is approximately 0", {
  dist_a <- c(0.5, 0.3, 0.2)
  cost <- path3_cost()

  result <- repertoire_wasserstein(dist_a, dist_a, cost,
                                    method = "sinkhorn", epsilon = 0.01)

  expect_true(is.list(result))
  expect_true("distance" %in% names(result))
  expect_equal(result$distance, 0, tolerance = 0.01)
})

test_that("repertoire_wasserstein is symmetric", {
  dist_a <- c(0.6, 0.3, 0.1)
  dist_b <- c(0.1, 0.3, 0.6)
  cost <- path3_cost()

  res_ab <- repertoire_wasserstein(dist_a, dist_b, cost,
                                    method = "sinkhorn", epsilon = 0.01)
  res_ba <- repertoire_wasserstein(dist_b, dist_a, cost,
                                    method = "sinkhorn", epsilon = 0.01)

  expect_equal(res_ab$distance, res_ba$distance, tolerance = 0.01)
})

test_that("repertoire_wasserstein Dirac masses give exact graph distance", {
  # Dirac at node 1 vs Dirac at node 3 -> cost should be d(1,3) = 2
  dist_a <- c(1, 0, 0)
  dist_b <- c(0, 0, 1)
  cost <- path3_cost()

  result <- repertoire_wasserstein(dist_a, dist_b, cost,
                                    method = "sinkhorn", epsilon = 0.1)

  # With entropic regularization, should approximate Wasserstein = 2

  expect_equal(result$distance, 2.0, tolerance = 0.5)
})

test_that("repertoire_wasserstein return_plan gives coupling matrix", {
  dist_a <- c(0.5, 0.3, 0.2)
  dist_b <- c(0.2, 0.3, 0.5)
  cost <- path3_cost()

  result <- repertoire_wasserstein(dist_a, dist_b, cost,
                                    method = "sinkhorn", epsilon = 0.01,
                                    return_plan = TRUE)

  expect_true("plan" %in% names(result))
  expect_true(is.matrix(result$plan))
  expect_equal(nrow(result$plan), 3)
  expect_equal(ncol(result$plan), 3)
  # Row sums should approximate dist_a, column sums should approximate dist_b
  expect_equal(rowSums(result$plan), dist_a, tolerance = 0.05)
  expect_equal(colSums(result$plan), dist_b, tolerance = 0.05)
})

test_that("repertoire_wasserstein exact uses the actual masses (regression)", {
  skip_if_not_installed("transport")
  cost <- path3_cost()
  # Dirac at node 1 vs node 3 -> exact W = d(1, 3) = 2 (exactly, no reg. slack)
  r13 <- repertoire_wasserstein(c(1, 0, 0), c(0, 0, 1), cost, method = "exact")
  expect_equal(r13$distance, 2.0, tolerance = 1e-8)
  # A different mass configuration MUST give a different distance. The old exact
  # path passed uniform point patterns and ignored dist_a/dist_b, so it returned
  # the same value regardless of the inputs.
  r_half <- repertoire_wasserstein(c(0.5, 0.5, 0), c(0, 0.5, 0.5), cost,
                                   method = "exact")
  expect_equal(r_half$distance, 1.0, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(r13$distance, r_half$distance)))
})

test_that("repertoire_wasserstein exact is symmetric with zero self-distance", {
  skip_if_not_installed("transport")
  cost <- path3_cost()
  a <- c(0.6, 0.3, 0.1); b <- c(0.1, 0.3, 0.6)
  expect_equal(repertoire_wasserstein(a, a, cost, method = "exact")$distance,
               0, tolerance = 1e-8)
  expect_equal(repertoire_wasserstein(a, b, cost, method = "exact")$distance,
               repertoire_wasserstein(b, a, cost, method = "exact")$distance,
               tolerance = 1e-8)
})

test_that("repertoire_wasserstein exact return_plan gives a valid coupling matrix", {
  skip_if_not_installed("transport")
  cost <- path3_cost()
  a <- c(0.5, 0.3, 0.2); b <- c(0.2, 0.3, 0.5)
  result <- repertoire_wasserstein(a, b, cost, method = "exact", return_plan = TRUE)
  expect_true(is.matrix(result$plan))
  expect_equal(dim(result$plan), c(3L, 3L))
  expect_equal(rowSums(result$plan), a, tolerance = 1e-8)
  expect_equal(colSums(result$plan), b, tolerance = 1e-8)
})

test_that("repertoire_wasserstein errors on different-length distributions", {
  expect_error(
    repertoire_wasserstein(c(0.5, 0.5), c(0.3, 0.3, 0.4),
                            matrix(0, 2, 2)),
    "same length"
  )
})

test_that("repertoire_wasserstein errors on wrong cost matrix dimensions", {
  expect_error(
    repertoire_wasserstein(c(0.5, 0.5), c(0.5, 0.5),
                            matrix(0, 3, 3)),
    "dimensions must match"
  )
})

test_that("repertoire_wasserstein errors on unnormalized distributions", {
  expect_error(
    repertoire_wasserstein(c(5, 5), c(0.5, 0.5), matrix(0, 2, 2)),
    "sum to approximately 1"
  )
})

# --------------------------------------------------------------------------
# cohort_ot_matrix()
# --------------------------------------------------------------------------

test_that("cohort_ot_matrix returns symmetric dist object", {
  d1 <- c(0.6, 0.3, 0.1)
  d2 <- c(0.1, 0.3, 0.6)
  d3 <- c(0.33, 0.34, 0.33)
  cost <- path3_cost()

  dists <- list(s1 = d1, s2 = d2, s3 = d3)
  result <- cohort_ot_matrix(dists, cost, method = "sinkhorn", epsilon = 0.01)

  expect_s3_class(result, "dist")
  mat <- as.matrix(result)
  expect_equal(nrow(mat), 3)
  # Symmetric
  expect_equal(mat, t(mat), tolerance = 1e-10)
  # Diagonal should be 0
  expect_equal(unname(diag(mat)), c(0, 0, 0))
  # Self-distances should be ~0 (already on diagonal)
})

test_that("cohort_ot_matrix preserves sample names", {
  d1 <- c(0.5, 0.5, 0.0)
  d2 <- c(0.0, 0.5, 0.5)
  cost <- path3_cost()

  dists <- list(alpha = d1, beta = d2)
  result <- cohort_ot_matrix(dists, cost, method = "sinkhorn", epsilon = 0.01)

  expect_true("alpha" %in% attr(result, "Labels"))
  expect_true("beta" %in% attr(result, "Labels"))
})

# --------------------------------------------------------------------------
# longitudinal_transport()
# --------------------------------------------------------------------------

test_that("longitudinal_transport returns correct structure with decomposition", {
  pre  <- c(0.7, 0.2, 0.1)
  post <- c(0.1, 0.2, 0.7)
  cost <- path3_cost()

  result <- longitudinal_transport(pre, post, cost,
                                    method = "sinkhorn", epsilon = 0.01,
                                    decompose = TRUE)

  expect_s3_class(result, "immNephila_transport")
  expect_true("total_cost" %in% names(result))
  expect_true("plan" %in% names(result))
  expect_true("persistent" %in% names(result))
  expect_true("short_range" %in% names(result))
  expect_true("long_range" %in% names(result))
  expect_true("persistent_fraction" %in% names(result))
  expect_true("short_range_fraction" %in% names(result))
  expect_true("long_range_fraction" %in% names(result))
  expect_true(result$total_cost > 0)
})

test_that("longitudinal_transport fractions sum to 1 (persistent + moved)", {
  pre  <- c(0.5, 0.3, 0.2)
  post <- c(0.2, 0.3, 0.5)
  cost <- path3_cost()

  result <- longitudinal_transport(pre, post, cost,
                                    method = "sinkhorn", epsilon = 0.01)

  total <- result$persistent + result$short_range + result$long_range
  # Total mass in the plan should sum to 1 (since distributions sum to 1)
  expect_equal(total, 1.0, tolerance = 0.05)
})

test_that("longitudinal_transport identical distributions have high persistence", {
  d <- c(0.5, 0.3, 0.2)
  cost <- path3_cost()

  result <- longitudinal_transport(d, d, cost,
                                    method = "sinkhorn", epsilon = 0.01)

  # Most mass should stay in place
  expect_true(result$persistent_fraction > 0.8)
  expect_equal(result$total_cost, 0, tolerance = 0.05)
})

test_that("longitudinal_transport without decompose omits components", {
  pre  <- c(0.5, 0.3, 0.2)
  post <- c(0.2, 0.3, 0.5)
  cost <- path3_cost()

  result <- longitudinal_transport(pre, post, cost,
                                    method = "sinkhorn", epsilon = 0.01,
                                    decompose = FALSE)

  expect_true("total_cost" %in% names(result))
  expect_null(result$persistent)
  expect_null(result$short_range)
})

test_that("print.immNephila_transport produces output", {
  d <- c(0.5, 0.3, 0.2)
  cost <- path3_cost()
  result <- longitudinal_transport(d, d, cost,
                                    method = "sinkhorn", epsilon = 0.01)

  expect_output(print(result), "immNephila Transport")
  expect_output(print(result), "Wasserstein")
})

# --------------------------------------------------------------------------
# transport_features()
# --------------------------------------------------------------------------

test_that("transport_features returns named numeric vector", {
  pre  <- c(0.5, 0.3, 0.2)
  post <- c(0.2, 0.3, 0.5)
  cost <- path3_cost()

  tr <- longitudinal_transport(pre, post, cost,
                                method = "sinkhorn", epsilon = 0.01)
  feats <- transport_features(tr)

  expect_true(is.numeric(feats))
  expect_true("total_wasserstein" %in% names(feats))
  expect_true("persistent_fraction" %in% names(feats))
  expect_true("flow_entropy" %in% names(feats))
  expect_true("max_flow" %in% names(feats))
  expect_true("n_active_flows" %in% names(feats))
})

test_that("transport_features with membership adds community features", {
  pre  <- c(0.5, 0.3, 0.2)
  post <- c(0.2, 0.3, 0.5)
  cost <- path3_cost()

  tr <- longitudinal_transport(pre, post, cost,
                                method = "sinkhorn", epsilon = 0.01)
  membership <- c(1, 1, 2)
  feats <- transport_features(tr, membership = membership)

  expect_true("max_flow_community" %in% names(feats))
  expect_true("flow_concentration" %in% names(feats))
})

test_that("transport_features errors on wrong input class", {
  expect_error(transport_features(list(total_cost = 1)),
               "must be from longitudinal_transport")
})

# --------------------------------------------------------------------------
# build_reference_graph() (basic tests without real data dependency)
# --------------------------------------------------------------------------

test_that("build_reference_graph adds samples vertex attribute", {
  cohort <- data.frame(
    cdr3_aa   = c("CASSLGQ", "CASSLGR", "CASSLGQ", "CASSFGQ"),
    v_gene    = c("TRBV1",   "TRBV1",   "TRBV1",   "TRBV2"),
    sample_id = c("s1",      "s1",      "s2",      "s2"),
    stringsAsFactors = FALSE
  )

  rg <- build_reference_graph(cohort, threshold = 0.3, filter_v = FALSE,
                               verbose = FALSE)

  expect_true(igraph::is_igraph(rg))
  expect_true("samples" %in% igraph::vertex_attr_names(rg))
  # CASSLGQ appears in s1 and s2
  cdr3s <- igraph::V(rg)$cdr3_aa
  casslgq_idx <- which(cdr3s == "CASSLGQ")
  if (length(casslgq_idx) == 1) {
    samples_list <- igraph::V(rg)$samples[[casslgq_idx]]
    expect_true(all(c("s1", "s2") %in% samples_list))
  }
})

test_that("build_reference_graph errors on missing sample_col", {
  cohort <- data.frame(cdr3_aa = "CASSLGQ", v_gene = "TRBV1",
                        stringsAsFactors = FALSE)

  expect_error(build_reference_graph(cohort, sample_col = "missing_col"),
               "not found")
})
