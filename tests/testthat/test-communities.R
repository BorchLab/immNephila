# tests/testthat/test-communities.R

# --------------------------------------------------------------------------
# detect_communities()
# --------------------------------------------------------------------------

test_that("detect_communities returns correct structure on Zachary karate graph", {

  g <- igraph::make_graph("Zachary")
  comm <- detect_communities(g, method = "leiden", resolution = 1.0,
                             objective = "modularity", seed = 42)


  expect_s3_class(comm, "immNephila_communities")
  expect_named(comm, c("membership", "n_communities", "modularity",
                        "sizes", "method", "resolution", "objective"))
  expect_equal(length(comm$membership), igraph::vcount(g))
  expect_true(comm$n_communities >= 1)
  expect_true(is.numeric(comm$modularity))
  expect_equal(comm$method, "leiden")
  expect_equal(comm$resolution, 1.0)
  expect_equal(comm$objective, "modularity")
  expect_equal(sum(comm$sizes), igraph::vcount(g))
})

test_that("detect_communities louvain method works", {
  g <- igraph::make_graph("Zachary")
  comm <- detect_communities(g, method = "louvain", resolution = 1.0, seed = 1)

  expect_s3_class(comm, "immNephila_communities")
  expect_equal(comm$method, "louvain")
  expect_true(comm$n_communities >= 2)
  expect_equal(length(comm$membership), igraph::vcount(g))
})

test_that("detect_communities walktrap method works", {
  g <- igraph::make_graph("Zachary")
  comm <- detect_communities(g, method = "walktrap", seed = 1)

  expect_s3_class(comm, "immNephila_communities")
  expect_equal(comm$method, "walktrap")
  expect_true(comm$n_communities >= 2)
})

test_that("detect_communities CPM objective works", {
  g <- igraph::make_graph("Zachary")
  comm <- detect_communities(g, method = "leiden", resolution = 0.05,
                             objective = "cpm", seed = 42)

  expect_equal(comm$objective, "cpm")
  expect_true(comm$n_communities >= 1)
})

test_that("detect_communities higher resolution produces more communities", {
  g <- igraph::make_graph("Zachary")
  comm_low <- detect_communities(g, method = "leiden", resolution = 0.01,
                                  objective = "cpm", seed = 42)
  comm_high <- detect_communities(g, method = "leiden", resolution = 5.0,
                                   objective = "cpm", seed = 42)

  expect_true(comm_high$n_communities >= comm_low$n_communities)
})

test_that("detect_communities errors on non-igraph input", {
  expect_error(detect_communities("not a graph"),
               "must be an igraph object")
})

test_that("detect_communities is reproducible with same seed", {
  g <- igraph::make_graph("Zachary")
  comm1 <- detect_communities(g, seed = 99)
  comm2 <- detect_communities(g, seed = 99)

  expect_identical(comm1$membership, comm2$membership)
})

test_that("print.immNephila_communities produces output", {
  g <- igraph::make_graph("Zachary")
  comm <- detect_communities(g, seed = 42)

  expect_output(print(comm), "immNephila Communities")
  expect_output(print(comm), "Method:")
})

# --------------------------------------------------------------------------
# community_epitope() with custom database
# --------------------------------------------------------------------------

test_that("community_epitope works with custom database", {
  # Build a small graph with known cdr3_aa vertex attributes
  seqs <- paste0("CASS", c("AA", "AB", "AC", "BA", "BB", "BC"))
  el <- data.frame(
    from = as.character(1:5),
    to   = as.character(c(2, 3, 5, 5, 6)),
    stringsAsFactors = FALSE
  )
  vd <- data.frame(
    name    = as.character(1:6),
    cdr3_aa = seqs,
    stringsAsFactors = FALSE
  )
  g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)

  membership <- c(1, 1, 1, 2, 2, 2)

  ref <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSBA", "CASSBB"),
    epitope = c("EpitopeA", "EpitopeA", "EpitopeB", "EpitopeB"),
    stringsAsFactors = FALSE
  )

  result <- community_epitope(g, membership, database = "custom",
                               reference = ref, min_overlap = 2)

  expect_s3_class(result, "data.frame")
  expect_true(nrow(result) == 2)
  expect_true("community_id" %in% names(result))
  expect_true("top_epitope" %in% names(result))
  expect_true("annotation_fraction" %in% names(result))

  # Community 1 has CASSAA, CASSAB -> EpitopeA

  row1 <- result[result$community_id == 1, ]
  expect_equal(row1$top_epitope, "EpitopeA")
  expect_equal(row1$n_annotated, 2L)

  # Community 2 has CASSBA, CASSBB -> EpitopeB
  row2 <- result[result$community_id == 2, ]
  expect_equal(row2$top_epitope, "EpitopeB")
  expect_equal(row2$n_annotated, 2L)
})

test_that("community_epitope returns NA for communities below min_overlap", {
  seqs <- paste0("CASS", c("AA", "AB", "AC"))
  vd <- data.frame(
    name    = as.character(1:3),
    cdr3_aa = seqs,
    stringsAsFactors = FALSE
  )
  el <- data.frame(from = "1", to = "2", stringsAsFactors = FALSE)
  g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)

  membership <- c(1, 1, 2)
  ref <- data.frame(
    cdr3_aa = c("CASSAA"),
    epitope = c("EpitopeX"),
    stringsAsFactors = FALSE
  )

  result <- community_epitope(g, membership, database = "custom",
                               reference = ref, min_overlap = 2)

  # Both communities have < 2 matches
  expect_true(all(is.na(result$top_epitope)))
})

test_that("community_epitope errors on missing cdr3_aa attribute", {
  g <- igraph::make_graph("Zachary")
  mem <- rep(1, igraph::vcount(g))
  ref <- data.frame(cdr3_aa = "X", epitope = "Y", stringsAsFactors = FALSE)

  expect_error(community_epitope(g, mem, database = "custom", reference = ref),
               "cdr3_aa")
})

test_that("community_epitope errors on non-igraph input", {
  expect_error(community_epitope("not a graph", c(1, 2), database = "custom",
                                  reference = data.frame(cdr3_aa = "X",
                                                          epitope = "Y")),
               "must be an igraph object")
})

test_that("community_epitope errors when custom reference is NULL", {
  g <- igraph::make_graph("Zachary")
  igraph::V(g)$cdr3_aa <- paste0("SEQ", seq_len(igraph::vcount(g)))
  mem <- rep(1, igraph::vcount(g))

  expect_error(community_epitope(g, mem, database = "custom", reference = NULL),
               "data.frame")
})

test_that("community_epitope errors when reference missing required columns", {
  g <- igraph::make_graph("Zachary")
  igraph::V(g)$cdr3_aa <- paste0("SEQ", seq_len(igraph::vcount(g)))
  mem <- rep(1, igraph::vcount(g))
  bad_ref <- data.frame(seq = "X", antigen = "Y", stringsAsFactors = FALSE)

  expect_error(community_epitope(g, mem, database = "custom",
                                  reference = bad_ref),
               "cdr3_aa.*epitope")
})

# --------------------------------------------------------------------------
# class_diversity()
# --------------------------------------------------------------------------

test_that("class_diversity with NULL similarity gives standard Hill numbers", {
  # Uniform distribution: all Hill numbers should equal species count
  counts <- c(a = 10, b = 10, c = 10, d = 10)
  div <- class_diversity(counts, similarity = NULL, q = c(0, 1, 2, Inf))

  expect_named(div, c("q0", "q1", "q2", "qInf"))
  # q=0: richness = 4

  expect_equal(div[["q0"]], 4)
  # For uniform distribution, all Hill numbers equal n
  expect_equal(div[["q1"]], 4, tolerance = 1e-6)
  expect_equal(div[["q2"]], 4, tolerance = 1e-6)
  expect_equal(div[["qInf"]], 4, tolerance = 1e-6)
})

test_that("class_diversity q=0 is richness", {
  counts <- c(a = 100, b = 1, c = 1)
  div <- class_diversity(counts, similarity = NULL, q = 0)

  expect_equal(div[["q0"]], 3)
})

test_that("class_diversity q=Inf is inverse of max frequency", {
  counts <- c(a = 50, b = 30, c = 20)
  div <- class_diversity(counts, similarity = NULL, q = Inf)
  p <- counts / sum(counts)

  # With identity similarity, Sp_i = p_i, so qInf = 1/max(p)
  expect_equal(div[["qInf"]], 1 / max(p), tolerance = 1e-6)
})

test_that("class_diversity decreases with increasing q for skewed distribution", {
  counts <- c(a = 100, b = 5, c = 3, d = 1, e = 1)
  div <- class_diversity(counts, similarity = NULL, q = c(0, 1, 2, Inf))

  # For non-uniform distributions: D(q=0) >= D(q=1) >= D(q=2) >= D(qInf)
  expect_true(div[["q0"]] >= div[["q1"]])
  expect_true(div[["q1"]] >= div[["q2"]])
  expect_true(div[["q2"]] >= div[["qInf"]])
})

test_that("class_diversity with similarity matrix reduces diversity", {
  counts <- c(a = 10, b = 10)
  # High similarity between species -> lower diversity than with identity
  S <- matrix(c(1, 0.9, 0.9, 1), nrow = 2)
  div_sim <- class_diversity(counts, similarity = S, q = 1)
  div_id  <- class_diversity(counts, similarity = NULL, q = 1)

  expect_true(div_sim[["q1"]] < div_id[["q1"]])
})

test_that("class_diversity errors on negative counts", {
  expect_error(class_diversity(c(a = -1, b = 5)),
               "non-negative")
})

test_that("class_diversity errors on wrong-dimension similarity matrix", {
  counts <- c(a = 10, b = 10, c = 10)
  S <- matrix(1, nrow = 2, ncol = 2)

  expect_error(class_diversity(counts, similarity = S, q = 1),
               "dimensions")
})

test_that("class_diversity handles single species", {
  counts <- c(a = 42)
  div <- class_diversity(counts, similarity = NULL, q = c(0, 1, 2, Inf))

  expect_equal(div[["q0"]], 1)
  expect_equal(div[["q1"]], 1, tolerance = 1e-6)
  expect_equal(div[["q2"]], 1, tolerance = 1e-6)
  expect_equal(div[["qInf"]], 1, tolerance = 1e-6)
})

test_that("class_diversity ignores zero counts", {
  counts <- c(a = 10, b = 0, c = 10)
  div <- class_diversity(counts, similarity = NULL, q = 0)

  # Zero-count species are removed, so richness = 2
  expect_equal(div[["q0"]], 2)
})

test_that("class_diversity accepts igraph as similarity", {
  counts <- c(a = 10, b = 10, c = 10)
  g <- igraph::make_full_graph(3)
  igraph::E(g)$weight <- 0.5

  div <- class_diversity(counts, similarity = g, q = 1, threshold = 0.30)

  expect_true(is.numeric(div[["q1"]]))
  expect_true(div[["q1"]] > 0)
})
