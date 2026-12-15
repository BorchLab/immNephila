# test-summarize_network.R
# Tests for summarize_network(), compare_networks(), public_hubs()

# ---------- helpers -----------------------------------------------------------
build_test_graph <- function(threshold = 0.15) {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  build_network(sub, weight_mode = "binary", threshold = threshold,
                filter_v = FALSE, verbose = FALSE)
}

# ---------- summarize_network() ----------------------------------------------
test_that("summarize_network returns immNephila_summary class", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "basic")
  expect_s3_class(s, "immNephila_summary")
})

test_that("summarize_network basic metrics contain expected fields", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "basic")
  expect_true(!is.null(s$basic))
  nms <- names(s$basic)
  expect_true("n_nodes" %in% nms)
  expect_true("n_edges" %in% nms)
  expect_true("density" %in% nms)
  expect_true("n_components" %in% nms)
  expect_true("largest_component_fraction" %in% nms)
  expect_true("mean_degree" %in% nms)
  expect_true("median_degree" %in% nms)
})

test_that("summarize_network basic metrics values are consistent", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "basic")
  expect_equal(s$basic$n_nodes, igraph::vcount(g))
  expect_equal(s$basic$n_edges, igraph::ecount(g))
  expect_true(s$basic$density >= 0 && s$basic$density <= 1)
  expect_true(s$basic$largest_component_fraction >= 0 &&
                s$basic$largest_component_fraction <= 1)
})

test_that("summarize_network degree metrics", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "degree")
  expect_true(!is.null(s$degree))
  expect_true("degree_gini" %in% names(s$degree))
  expect_true("max_degree" %in% names(s$degree))
  expect_true("hub_count" %in% names(s$degree))
  expect_true(s$degree$degree_gini >= 0 && s$degree$degree_gini <= 1)
})

test_that("summarize_network clustering metrics", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "clustering")
  expect_true(!is.null(s$clustering))
  expect_true("global_transitivity" %in% names(s$clustering))
  expect_true("mean_local_transitivity" %in% names(s$clustering))
})

test_that("summarize_network centrality metrics", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "centrality")
  expect_true(!is.null(s$centrality))
  expect_true("mean_betweenness" %in% names(s$centrality))
  expect_true("mean_pagerank" %in% names(s$centrality))
})

test_that("summarize_network community metrics", {
  g <- build_test_graph(threshold = 0.3)
  s <- summarize_network(g, metrics = "community")
  expect_true(!is.null(s$community))
  expect_true("n_communities" %in% names(s$community))
  expect_true("modularity" %in% names(s$community))
  expect_true(s$community$n_communities >= 1)
})

test_that("summarize_network multiple metrics at once", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = c("basic", "degree"))
  expect_true(!is.null(s$basic))
  expect_true(!is.null(s$degree))
  expect_null(s$clustering)
})

test_that("summarize_network errors on non-igraph", {
  expect_error(summarize_network("not_a_graph"),
               "must be an igraph object")
})

test_that("summarize_network print method works", {
  g <- build_test_graph()
  s <- summarize_network(g, metrics = "basic")
  expect_output(print(s), "immNephila Network Summary")
})

# ---------- compare_networks() -----------------------------------------------
test_that("compare_networks returns data.frame with expected structure", {
  data(nephila_example, package = "immNephila")
  s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
  g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  df <- compare_networks(g1, g2, metrics = "basic")
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 2)
  expect_true("network" %in% names(df))
  expect_true("n_nodes" %in% names(df))
  expect_true("n_edges" %in% names(df))
})

test_that("compare_networks with named list input", {
  data(nephila_example, package = "immNephila")
  s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
  g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  df <- compare_networks(graphs = list(pre = g1, post = g2), metrics = "basic")
  expect_equal(df$network, c("pre", "post"))
})

test_that("compare_networks errors with fewer than 2 networks", {
  data(nephila_example, package = "immNephila")
  s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  expect_error(compare_networks(g1, metrics = "basic"),
               "At least two networks")
})

test_that("compare_networks auto-names networks", {
  data(nephila_example, package = "immNephila")
  s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
  g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  df <- compare_networks(g1, g2, metrics = "basic")
  expect_equal(df$network, c("network_1", "network_2"))
})

# ---------- public_hubs() ----------------------------------------------------
test_that("public_hubs returns data.frame with expected columns", {
  g <- build_test_graph(threshold = 0.3)
  hubs <- public_hubs(g, top_n = 5)
  expect_s3_class(hubs, "data.frame")
  expect_true(all(c("name", "degree", "betweenness", "pagerank") %in%
                    names(hubs)))
})

test_that("public_hubs respects top_n", {
  g <- build_test_graph(threshold = 0.3)
  hubs <- public_hubs(g, top_n = 3)
  expect_lte(nrow(hubs), 3)
})

test_that("public_hubs with explicit min_degree", {
  g <- build_test_graph(threshold = 0.3)
  hubs <- public_hubs(g, min_degree = 1, top_n = 100)
  if (nrow(hubs) > 0) {
    expect_true(all(hubs$degree >= 1))
  }
})

test_that("public_hubs sorted by degree descending", {
  g <- build_test_graph(threshold = 0.3)
  hubs <- public_hubs(g, min_degree = 1, top_n = 100)
  if (nrow(hubs) > 1) {
    expect_true(all(diff(hubs$degree) <= 0))
  }
})

test_that("public_hubs with high min_degree returns empty data.frame", {
  g <- build_test_graph()
  hubs <- public_hubs(g, min_degree = 99999)
  expect_equal(nrow(hubs), 0)
  expect_true(all(c("name", "degree", "betweenness", "pagerank") %in%
                    names(hubs)))
})

test_that("public_hubs return_subgraph attaches igraph", {
  g <- build_test_graph(threshold = 0.3)
  hubs <- public_hubs(g, min_degree = 1, top_n = 5,
                      return_subgraph = TRUE)
  if (nrow(hubs) > 0) {
    sg <- attr(hubs, "subgraph")
    expect_true(igraph::is_igraph(sg))
  }
})

test_that("public_hubs includes cdr3_aa when available", {
  g <- build_test_graph(threshold = 0.3)
  hubs <- public_hubs(g, min_degree = 1, top_n = 5)
  if (nrow(hubs) > 0) {
    expect_true("cdr3_aa" %in% names(hubs))
  }
})

test_that("public_hubs errors on non-igraph", {
  expect_error(public_hubs("not_a_graph"),
               "must be an igraph object")
})

test_that("public_hubs errors on non-numeric min_degree", {
  g <- build_test_graph()
  expect_error(public_hubs(g, min_degree = "high"),
               "must be a single numeric value")
})


# --------------------------------------------------------------------------
# Unimplemented options fail loudly; centrality scales with a cutoff
# --------------------------------------------------------------------------

test_that("compare_networks errors on the unimplemented permutation test", {
  g1 <- igraph::make_graph("Zachary")
  g2 <- igraph::make_ring(20)
  expect_error(compare_networks(g1, g2, metrics = "basic",
                                test = "permutation"),
               "not implemented")
  expect_error(compare_networks(g1, g2, metrics = "basic", n_perm = 100),
               "not implemented")
  expect_no_error(compare_networks(g1, g2, metrics = "basic"))
})

test_that("compare_networks forwards community arguments", {
  g1 <- igraph::make_graph("Zachary")
  g2 <- igraph::make_ring(20)
  lo <- compare_networks(g1, g2, metrics = "community",
                         community_method = "louvain", resolution = 0.2)
  hi <- compare_networks(g1, g2, metrics = "community",
                         community_method = "louvain", resolution = 3)
  expect_true(all(hi$n_communities >= lo$n_communities))
  expect_true(any(hi$n_communities > lo$n_communities))
})

test_that("centrality is exact by default on small graphs and records it", {
  g <- igraph::make_graph("Zachary")
  s <- summarize_network(g, metrics = "centrality")
  expect_true(is.na(s$centrality$cutoff))
  expect_equal(s$centrality$mean_betweenness,
               mean(igraph::betweenness(g, normalized = TRUE)))
})

test_that("centrality switches to a recorded cutoff above the size limit", {
  g <- igraph::make_graph("Zachary")
  withr::local_options(immNephila.exact_centrality_nodes = 10)
  expect_message(s <- summarize_network(g, metrics = "centrality"),
                 "at most 2 hops")
  expect_equal(s$centrality$cutoff, 2)
  expect_equal(s$centrality$mean_betweenness,
               mean(igraph::betweenness(g, normalized = TRUE, cutoff = 2)))

  # Explicit choices are silent
  expect_no_message(
    s_exact <- summarize_network(g, metrics = "centrality",
                                 centrality_cutoff = -1)
  )
  expect_true(is.na(s_exact$centrality$cutoff))
  expect_error(summarize_network(g, metrics = "centrality",
                                 centrality_cutoff = 0),
               "centrality_cutoff")
})

test_that("public_hubs records the betweenness cutoff", {
  g <- igraph::make_graph("Zachary")
  h <- public_hubs(g, min_degree = 5)
  expect_true(is.na(attr(h, "centrality_cutoff")))
  h2 <- public_hubs(g, min_degree = 5, centrality_cutoff = 2)
  expect_equal(attr(h2, "centrality_cutoff"), 2)
  expect_equal(nrow(h), nrow(h2))
})


test_that("min_block defaults to keeping every block, bit for bit", {
  # The default must reproduce the unfiltered statistic exactly, because every
  # published block_largest_component_fraction in the analysis was computed
  # without the argument. sum(n_block) is n when nothing is dropped.
  data(nephila_example)
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, threshold = 0.2, filter_v = TRUE, verbose = FALSE)
  comp <- igraph::components(g)
  expect_false(is.na(immNephila:::.block_component_fraction(g, comp)))

  expect_identical(
    immNephila:::.block_component_fraction(g, comp, min_block = 1L),
    immNephila:::.block_component_fraction(g, comp))
  expect_identical(
    summarize_network(g, metrics = "basic")$basic$block_largest_component_fraction,
    summarize_network(g, metrics = "basic",
                      min_block = 1L)$basic$block_largest_component_fraction)
})

test_that("min_block drops small blocks from both terms", {
  # Three blocks: one of 4 fully connected, one of 4 fully disconnected, and
  # one singleton. The singleton scores 1/1 and has nothing to connect, so it
  # inflates the unfiltered statistic. Dropping it must change the value and
  # the denominator together.
  g <- igraph::make_empty_graph(n = 9, directed = FALSE)
  g <- igraph::add_edges(g, c(1, 2, 2, 3, 3, 4))      # block A, one component
  igraph::V(g)$block <- c(rep("A", 4), rep("B", 4), "C")
  comp <- igraph::components(g)

  all_blocks <- immNephila:::.block_component_fraction(g, comp, min_block = 1L)
  no_single  <- immNephila:::.block_component_fraction(g, comp, min_block = 2L)

  # A contributes 4, B contributes 1 (four isolates), C contributes 1.
  expect_equal(all_blocks, (4 + 1 + 1) / 9)
  expect_equal(no_single, (4 + 1) / 8)
  expect_true(no_single < all_blocks)
})

test_that("min_block returns NA when it drops every block", {
  g <- igraph::make_empty_graph(n = 3, directed = FALSE)
  igraph::V(g)$block <- c("A", "B", "C")
  comp <- igraph::components(g)
  expect_true(is.na(
    immNephila:::.block_component_fraction(g, comp, min_block = 2L)))
})

test_that("summarize_network rejects a nonsense min_block", {
  data(nephila_example)
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
  expect_error(summarize_network(g, metrics = "basic", min_block = 0),
               "must be a single number")
  expect_error(summarize_network(g, metrics = "basic", min_block = c(2, 3)),
               "must be a single number")
})
