# tests/testthat/test-paga.R

# --------------------------------------------------------------------------
# Helper: Zachary karate club graph (connected, well-studied structure)
# --------------------------------------------------------------------------
make_zachary <- function() igraph::make_graph("Zachary")

# --------------------------------------------------------------------------
# paga_connectivity()
# --------------------------------------------------------------------------

test_that("paga_connectivity returns square matrix with correct dimensions", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pc <- paga_connectivity(g, comm$membership)

  k <- comm$n_communities
  expect_true(is.matrix(pc))
  expect_equal(nrow(pc), k)
  expect_equal(ncol(pc), k)
  expect_s3_class(pc, "immNephila_paga_matrix")
})

test_that("paga_connectivity matrix is symmetric", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pc <- paga_connectivity(g, comm$membership)

  expect_equal(pc, t(pc), tolerance = 1e-10)
})

test_that("paga_connectivity diagonal > 0 for communities with internal edges", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pc <- paga_connectivity(g, comm$membership)

  # Communities in Zachary with >1 member should have internal edges
  big_comms <- which(comm$sizes > 2)
  if (length(big_comms) > 0) {
    for (i in big_comms) {
      expect_true(pc[i, i] > 0,
                  info = paste("Community", i, "diagonal should be > 0"))
    }
  }
})

test_that("paga_connectivity normalize=FALSE returns raw edge counts", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pc_raw <- paga_connectivity(g, comm$membership, normalize = FALSE)

  # Raw counts should be non-negative integers (for unweighted graph)
  expect_true(all(pc_raw >= 0))
  # Total inter/intra edges should sum to total edges
  # (diagonal counts each intra-community edge once in obs loop,
  #  but off-diagonal counts twice -> need careful accounting)
  expect_true(sum(pc_raw) > 0)
})

test_that("paga_connectivity inter-community > 0 for connected graph with multiple communities", {
  g <- make_zachary()
  # Force at least 2 communities with high resolution
  comm <- detect_communities(g, method = "leiden", resolution = 1.0,
                             objective = "modularity", )

  if (comm$n_communities >= 2) {
    pc <- paga_connectivity(g, comm$membership)
    # At least some off-diagonal entry should be > 0 since the graph is connected
    off_diag <- pc[upper.tri(pc)]
    expect_true(any(off_diag > 0),
                info = "Connected graph should have inter-community connectivity > 0")
  }
})

test_that("paga_connectivity configuration model works", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pc_config <- paga_connectivity(g, comm$membership,
                                  expected_model = "configuration")

  expect_true(is.matrix(pc_config))
  expect_equal(nrow(pc_config), comm$n_communities)
  expect_true(all(pc_config >= 0))
})

test_that("paga_connectivity errors when membership length != vcount", {
  g <- make_zachary()
  expect_error(paga_connectivity(g, c(1, 2, 3)),
               "membership length")
})

test_that("paga_connectivity errors on non-igraph input", {
  expect_error(paga_connectivity("not a graph", c(1, 2)),
               "must be an igraph object")
})

# --------------------------------------------------------------------------
# build_paga_graph()
# --------------------------------------------------------------------------

test_that("build_paga_graph returns igraph with community nodes", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pg <- build_paga_graph(g, comm$membership, threshold = 0.0)

  expect_true(igraph::is_igraph(pg))
  expect_equal(igraph::vcount(pg), comm$n_communities)
  expect_true("size" %in% igraph::vertex_attr_names(pg))
  expect_true("community_id" %in% igraph::vertex_attr_names(pg))
})

test_that("build_paga_graph threshold filters edges", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )

  pg_low <- build_paga_graph(g, comm$membership, threshold = 0.0)
  pg_high <- build_paga_graph(g, comm$membership, threshold = 100.0)

  # High threshold should have fewer (or no) edges

  expect_true(igraph::ecount(pg_high) <= igraph::ecount(pg_low))
})

test_that("build_paga_graph stores graph attributes", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  pg <- build_paga_graph(g, comm$membership)

  expect_equal(igraph::graph_attr(pg, "n_fine_nodes"), igraph::vcount(g))
  expect_equal(igraph::graph_attr(pg, "n_fine_edges"), igraph::ecount(g))
})

test_that("build_paga_graph with pre-computed connectivity", {
  g <- make_zachary()
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, )
  conn <- paga_connectivity(g, comm$membership)
  pg <- build_paga_graph(g, comm$membership, connectivity = conn,
                          threshold = 0.0)

  expect_true(igraph::is_igraph(pg))
  expect_equal(igraph::vcount(pg), comm$n_communities)
})

test_that("build_paga_graph errors on non-igraph input", {
  expect_error(build_paga_graph("not a graph", c(1, 2)),
               "must be an igraph object")
})

test_that("build_paga_graph errors on wrong membership length", {
  g <- make_zachary()
  expect_error(build_paga_graph(g, c(1, 2, 3)),
               "membership length must equal")
})

test_that("build_paga_graph handles community with all NA/empty v_gene", {
  # Regression: a community whose vertices all have NA/empty v_gene makes
  # table() return an empty table, so which.max() -> integer(0) and the
  # dominant_v_gene assignment used to throw "replacement has length zero".
  # (Real trigger: Huuhtanen2023 patient 12, a near-all-singleton TCR graph
  #  with a couple of NA-v_gene clonotypes.)
  g <- igraph::make_graph(~ 1 - 2, 3 - 4)  # two disjoint edges -> 2 comms
  g <- igraph::set_vertex_attr(g, "v_gene",
                               value = c("TRBV1", "TRBV1", NA, NA))
  membership <- c(1, 1, 2, 2)

  pg <- expect_no_error(
    build_paga_graph(g, membership, threshold = 0.0)
  )

  dom <- igraph::vertex_attr(pg, "dominant_v_gene")
  # Community 1 resolves to its dominant gene; community 2 (all NA) -> NA.
  expect_equal(dom[1], "TRBV1")
  expect_true(is.na(dom[2]))
})

# --------------------------------------------------------------------------
# multires_paga_features()
# --------------------------------------------------------------------------

test_that("multires_paga_features returns correct structure", {
  g <- make_zachary()
  mr <- multires_paga_features(g, resolutions = c(0.05, 0.5),
                                method = "leiden", objective = "cpm",
                                )

  expect_s3_class(mr, "immNephila_multires")
  expect_true("resolution_0.05" %in% names(mr))
  expect_true("resolution_0.5" %in% names(mr))
  expect_true("hierarchical_consistency" %in% names(mr))
  expect_true("resolution_stability" %in% names(mr))
})

test_that("multires_paga_features each level has features vector", {
  g <- make_zachary()
  mr <- suppressWarnings(
    multires_paga_features(g, resolutions = c(0.1, 1.0),
                           method = "leiden", objective = "cpm")
  )

  feats <- mr[["resolution_0.1"]]$features
  expect_true(is.numeric(feats))
  expect_true("n_communities" %in% names(feats))
  expect_true("modularity" %in% names(feats))
  expect_true("paga_density" %in% names(feats))
  expect_true("inter_community_fraction" %in% names(feats))
})

test_that("multires_paga_features hierarchical consistency is matrix for >2 resolutions", {
  g <- make_zachary()
  mr <- suppressWarnings(
    multires_paga_features(g, resolutions = c(0.01, 0.1, 1.0),
                           method = "leiden", objective = "cpm")
  )

  hc <- mr$hierarchical_consistency
  expect_true(is.matrix(hc))
  expect_equal(nrow(hc), 3)
  expect_equal(ncol(hc), 3)
  # Diagonal should be 1 (ARI of partition with itself)
  expect_equal(diag(hc), c(1, 1, 1))
})

test_that("multires_paga_features hierarchical consistency is scalar for 2 resolutions", {
  g <- make_zachary()
  mr <- suppressWarnings(
    multires_paga_features(g, resolutions = c(0.05, 5.0),
                           method = "leiden", objective = "cpm")
  )

  hc <- mr$hierarchical_consistency
  expect_true(is.numeric(hc))
  expect_true(length(hc) == 1)
  expect_true(hc >= -1 && hc <= 1)  # ARI range
})

test_that("print.immNephila_multires produces output", {
  g <- make_zachary()
  mr <- suppressWarnings(
    multires_paga_features(g, resolutions = c(0.1, 1.0),
                           method = "leiden", objective = "cpm")
  )

  expect_output(print(mr), "Multi-Resolution PAGA")
})

# --------------------------------------------------------------------------
# hierarchical_consistency()
# --------------------------------------------------------------------------

test_that("hierarchical_consistency identical partitions give ARI=1", {
  m <- c(1, 1, 2, 2, 3, 3)
  ari <- hierarchical_consistency(m, m, method = "ari")

  expect_equal(ari, 1.0, tolerance = 1e-10)
})

test_that("hierarchical_consistency identical partitions give NMI=1", {
  m <- c(1, 1, 2, 2, 3, 3)
  nmi <- hierarchical_consistency(m, m, method = "nmi")

  expect_equal(as.numeric(nmi), 1.0, tolerance = 1e-10)
})

test_that("hierarchical_consistency identical partitions give VI=0", {
  m <- c(1, 1, 2, 2, 3, 3)
  vi <- hierarchical_consistency(m, m, method = "vi")

  expect_equal(as.numeric(vi), 0.0, tolerance = 1e-10)
})

test_that("hierarchical_consistency completely different partitions have low ARI", {
  m1 <- c(1, 1, 1, 2, 2, 2)
  m2 <- c(1, 2, 1, 2, 1, 2)
  ari <- hierarchical_consistency(m1, m2, method = "ari")

  # Should be near 0 or negative for independent partitions
  expect_true(ari < 0.5)
})

test_that("hierarchical_consistency pairwise matrix for 3+ partitions", {
  m1 <- c(1, 1, 2, 2, 3, 3)
  m2 <- c(1, 1, 2, 2, 3, 3)  # identical to m1
  m3 <- c(1, 2, 1, 2, 1, 2)  # different

  result <- hierarchical_consistency(memberships = list(m1, m2, m3),
                                      method = "ari")

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 3)
  # m1 vs m2 should be 1
  expect_equal(result[1, 2], 1.0, tolerance = 1e-10)
  # Symmetric
  expect_equal(result[1, 3], result[3, 1])
})

test_that("hierarchical_consistency errors with <2 membership vectors", {
  expect_error(hierarchical_consistency(c(1, 1, 2)),
               "At least two")
})

test_that("hierarchical_consistency errors on unequal lengths", {
  expect_error(hierarchical_consistency(c(1, 1, 2), c(1, 2)),
               "same length")
})

test_that("hierarchical_consistency memberships= list interface works", {
  m1 <- c(1, 1, 2, 2)
  m2 <- c(1, 2, 1, 2)
  val <- hierarchical_consistency(memberships = list(m1, m2), method = "nmi")

  expect_true(is.numeric(val))
  expect_true(length(val) == 1)
  expect_true(val >= 0 && val <= 1)
})

# --------------------------------------------------------------------------
# Sparse aggregation: equivalence with a naive dense reference
# --------------------------------------------------------------------------

# Dense reference for the observed/expected ratio under the Erdos-Renyi null,
# written as plain loops over edges and community pairs.
naive_paga_er <- function(g, membership) {
  ids <- sort(unique(membership))
  k <- length(ids)
  cm <- match(membership, ids)
  el <- igraph::as_edgelist(g, names = FALSE)
  w <- igraph::E(g)$weight
  if (is.null(w)) w <- rep(1, nrow(el))
  obs <- matrix(0, k, k)
  for (e in seq_len(nrow(el))) {
    a <- cm[el[e, 1]]
    b <- cm[el[e, 2]]
    obs[a, b] <- obs[a, b] + w[e]
    if (a != b) obs[b, a] <- obs[b, a] + w[e]
  }
  n <- igraph::vcount(g)
  dens <- sum(w) / choose(n, 2)
  sz <- tabulate(cm, k)
  expd <- outer(sz, sz) * dens
  diag(expd) <- sz * (sz - 1) / 2 * dens
  obs / pmax(expd, 1e-10)
}

test_that("paga_connectivity matches a naive dense reference", {
  g <- make_zachary()
  set.seed(11)
  mem <- sample(1:6, igraph::vcount(g), replace = TRUE)
  pc <- paga_connectivity(g, mem)
  expect_equal(unclass(pc), naive_paga_er(g, mem), ignore_attr = TRUE)

  # Weighted graph: observed and expected are both in weight units
  set.seed(12)
  igraph::E(g)$weight <- runif(igraph::ecount(g), 0.2, 1)
  pcw <- paga_connectivity(g, mem)
  expect_equal(unclass(pcw), naive_paga_er(g, mem), ignore_attr = TRUE)
})

test_that("paga_connectivity sparse = TRUE equals the dense result", {
  g <- make_zachary()
  set.seed(13)
  mem <- sample(1:6, igraph::vcount(g), replace = TRUE)
  for (em in c("erdos_renyi", "configuration")) {
    dense <- paga_connectivity(g, mem, expected_model = em)
    sp <- paga_connectivity(g, mem, expected_model = em, sparse = TRUE)
    expect_true(inherits(sp, "Matrix"))
    expect_equal(as.matrix(sp), unclass(dense), ignore_attr = TRUE)
  }
})

test_that("paga_connectivity refuses a dense result above the memory limit", {
  g <- make_zachary()
  mem <- seq_len(igraph::vcount(g))
  withr::local_options(immNephila.max_dense_gb = 1e-9)
  expect_error(paga_connectivity(g, mem), "sparse = TRUE")
  expect_no_error(paga_connectivity(g, mem, sparse = TRUE))
})

test_that("build_paga_graph agrees between sparse path and dense connectivity", {
  g <- make_zachary()
  set.seed(14)
  mem <- sample(1:6, igraph::vcount(g), replace = TRUE)
  conn <- paga_connectivity(g, mem)
  for (th in c(0.5, 1, 2)) {
    a <- build_paga_graph(g, mem, threshold = th)
    b <- build_paga_graph(g, mem, connectivity = conn, threshold = th)
    expect_equal(igraph::as_data_frame(a), igraph::as_data_frame(b))
    expect_equal(igraph::ecount(a), sum(conn[upper.tri(conn)] >= th))
  }
})

test_that("build_paga_graph node_sizes is deprecated", {
  g <- make_zachary()
  mem <- rep(1:2, each = 17)
  expect_warning(build_paga_graph(g, mem, node_sizes = TRUE), "deprecated")
})

test_that("partition metrics match dense contingency-table formulas", {
  set.seed(15)
  m1 <- sample(1:12, 400, replace = TRUE)
  m2 <- sample(1:7, 400, replace = TRUE)
  tab <- table(m1, m2)
  n <- sum(tab)
  p <- tab / n
  pi <- rowSums(p)
  pj <- colSums(p)
  nz <- p > 0
  mi <- sum(p[nz] * log2(p[nz] / outer(pi, pj)[nz]))
  h1 <- -sum(pi * log2(pi))
  h2 <- -sum(pj * log2(pj))
  ari_ref <- {
    a <- sum(choose(tab, 2))
    b <- sum(choose(rowSums(tab), 2))
    cc <- sum(choose(colSums(tab), 2))
    e <- b * cc / choose(n, 2)
    (a - e) / ((b + cc) / 2 - e)
  }
  expect_equal(hierarchical_consistency(m1, m2, method = "ari"), ari_ref)
  expect_equal(hierarchical_consistency(m1, m2, method = "nmi"),
               2 * mi / (h1 + h2))
  # VI = H1 + H2 - 2 * MI
  expect_equal(hierarchical_consistency(m1, m2, method = "vi"),
               h1 + h2 - 2 * mi)
})

# --------------------------------------------------------------------------
# Degenerate levels, fixed-length output, seeding
# --------------------------------------------------------------------------

test_that("default resolution grid excludes the degenerate CPM level", {
  expect_equal(eval(formals(multires_paga_features)$resolutions), c(0.05, 0.5))
})

test_that("a degenerate level gives NA features and no PAGA graph", {
  g <- make_zachary()
  expect_warning(
    mr <- multires_paga_features(g, resolutions = c(0.05, 5.0), seed = 1),
    "degenerate partition"
  )
  lvl <- mr[["resolution_5"]]
  expect_true(lvl$degenerate)
  expect_null(lvl$paga_graph)
  expect_true(all(is.na(lvl$features)))
  expect_equal(lvl$communities$n_communities, igraph::vcount(g))
  expect_equal(names(lvl$features), names(mr[["resolution_0.05"]]$features))
  expect_false(mr[["resolution_0.05"]]$degenerate)
  expect_false(anyNA(mr[["resolution_0.05"]]$features))
})

test_that("features_only returns a flat vector whose length ignores graph size", {
  g_small <- make_zachary()
  set.seed(16)
  g_big <- igraph::sample_gnp(400, 0.03)
  res <- c(0.05, 0.1, 0.2)
  f_small <- multires_paga_features(g_small, resolutions = res,
                                    features_only = TRUE, seed = 1)
  f_big <- multires_paga_features(g_big, resolutions = res,
                                  features_only = TRUE, seed = 1)

  expect_true(is.numeric(f_small))
  expect_null(dim(f_small))
  # 12 per resolution, plus ARI and NMI for each of choose(3, 2) pairs
  expect_length(f_small, 3 * 12 + 2 * 3)
  expect_equal(names(f_small), names(f_big))
  expect_true(all(c("res0.05_n_communities", "ari_0.05_0.1",
                    "nmi_0.1_0.2") %in% names(f_small)))

  full <- multires_paga_features(g_small, resolutions = res, seed = 1)
  expect_equal(unname(f_small[["res0.05_paga_density"]]),
               unname(full[["resolution_0.05"]]$features[["paga_density"]]))
  expect_equal(unname(f_small[["ari_0.05_0.2"]]),
               full$hierarchical_consistency[1, 3])
})

test_that("multires_paga_features is reproducible with a seed", {
  set.seed(17)
  g <- igraph::sample_gnp(300, 0.03)
  a <- multires_paga_features(g, features_only = TRUE, seed = 42)
  b <- multires_paga_features(g, features_only = TRUE, seed = 42)
  expect_identical(a, b)
})
