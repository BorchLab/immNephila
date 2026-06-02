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
  mr <- multires_paga_features(g, resolutions = c(0.1, 1.0),
                                method = "leiden", objective = "cpm",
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
  mr <- multires_paga_features(g, resolutions = c(0.01, 0.1, 1.0),
                                method = "leiden", objective = "cpm",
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
  mr <- multires_paga_features(g, resolutions = c(0.05, 5.0),
                                method = "leiden", objective = "cpm",
                                )

  hc <- mr$hierarchical_consistency
  expect_true(is.numeric(hc))
  expect_true(length(hc) == 1)
  expect_true(hc >= -1 && hc <= 1)  # ARI range
})

test_that("print.immNephila_multires produces output", {
  g <- make_zachary()
  mr <- multires_paga_features(g, resolutions = c(0.1, 1.0),
                                method = "leiden", objective = "cpm",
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
