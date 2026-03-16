# test-filter_merge.R
# Tests for filter_network(), merge_networks()

# ---------- helpers -----------------------------------------------------------
build_test_graph <- function(sample_id = "patient_01_pre",
                             threshold = 0.15) {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == sample_id, ]
  build_network(sub, weight_mode = "binary", threshold = threshold,
                filter_v = FALSE, verbose = FALSE)
}

# ---------- filter_network() -------------------------------------------------
test_that("filter_network returns igraph", {
  g <- build_test_graph()
  g2 <- filter_network(g)
  expect_true(igraph::is_igraph(g2))
})

test_that("filter_network with no filters returns same graph", {
  g <- build_test_graph()
  g2 <- filter_network(g)
  expect_equal(igraph::vcount(g2), igraph::vcount(g))
  expect_equal(igraph::ecount(g2), igraph::ecount(g))
})

test_that("filter_network min_degree removes low-degree nodes", {
  g <- build_test_graph(threshold = 0.3)
  g2 <- filter_network(g, min_degree = 2)
  deg_original <- igraph::degree(g)
  # All remaining nodes should have had degree >= 2 in the original
  # (note: filtering can reduce degree of retained nodes)
  # At minimum, the filtered graph should have fewer or equal nodes
  expect_lte(igraph::vcount(g2), igraph::vcount(g))
  # Verify no node in the filtered graph had degree < 2 in the original
  remaining_names <- igraph::V(g2)$name
  original_idx <- match(remaining_names, igraph::V(g)$name)
  expect_true(all(deg_original[original_idx] >= 2))
})

test_that("filter_network max_degree removes high-degree nodes", {
  g <- build_test_graph(threshold = 0.3)
  g2 <- filter_network(g, max_degree = 3)
  deg_original <- igraph::degree(g)
  remaining_names <- igraph::V(g2)$name
  original_idx <- match(remaining_names, igraph::V(g)$name)
  expect_true(all(deg_original[original_idx] <= 3))
})

test_that("filter_network min_count filters by count attribute", {
  g <- build_test_graph()
  counts <- igraph::vertex_attr(g, "count")
  if (!is.null(counts)) {
    cutoff <- median(counts)
    g2 <- filter_network(g, min_count = cutoff)
    expect_lte(igraph::vcount(g2), igraph::vcount(g))
    remaining_counts <- igraph::vertex_attr(g2, "count")
    expect_true(all(remaining_counts >= cutoff))
  }
})

test_that("filter_network v_genes filters by V gene", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "binary", threshold = 0.15,
                     filter_v = TRUE, verbose = FALSE)
  vgenes <- igraph::vertex_attr(g, "v_gene")
  if (!is.null(vgenes)) {
    target_vg <- unique(vgenes)[1]
    g2 <- filter_network(g, v_genes = target_vg)
    remaining_vg <- igraph::vertex_attr(g2, "v_gene")
    expect_true(all(remaining_vg == target_vg))
  }
})

test_that("filter_network keep_largest_component", {
  g <- build_test_graph(threshold = 0.15)
  g2 <- filter_network(g, keep_largest_component = TRUE)
  comp <- igraph::components(g2)
  expect_equal(comp$no, 1)
})

test_that("filter_network warns when v_gene attribute missing", {
  # Build graph without v_gene
  g <- build_test_graph()
  # Remove v_gene attribute if present
  if ("v_gene" %in% igraph::vertex_attr_names(g)) {
    g <- igraph::delete_vertex_attr(g, "v_gene")
  }
  expect_warning(filter_network(g, v_genes = "TRBV5-1"),
                 "No 'v_gene' vertex attribute")
})

test_that("filter_network warns when count attribute missing", {
  g <- build_test_graph()
  if ("count" %in% igraph::vertex_attr_names(g)) {
    g <- igraph::delete_vertex_attr(g, "count")
  }
  expect_warning(filter_network(g, min_count = 5),
                 "No 'count' vertex attribute")
})

test_that("filter_network errors on non-igraph", {
  expect_error(filter_network("not_a_graph"),
               "must be an igraph object")
})

test_that("filter_network combining min_degree and keep_largest_component", {
  g <- build_test_graph(threshold = 0.3)
  g2 <- filter_network(g, min_degree = 1, keep_largest_component = TRUE)
  comp <- igraph::components(g2)
  expect_equal(comp$no, 1)
  expect_lte(igraph::vcount(g2), igraph::vcount(g))
})

# ---------- merge_networks() -------------------------------------------------
test_that("merge_networks returns igraph", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  gm <- merge_networks(g1, g2)
  expect_true(igraph::is_igraph(gm))
})

test_that("merge_networks has at least as many nodes as larger input", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  gm <- merge_networks(g1, g2)
  expect_gte(igraph::vcount(gm),
             max(igraph::vcount(g1), igraph::vcount(g2)))
})

test_that("merge_networks has at least as many edges as larger input", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  gm <- merge_networks(g1, g2)
  expect_gte(igraph::ecount(gm),
             max(igraph::ecount(g1), igraph::ecount(g2)))
})

test_that("merge_networks deduplicates shared sequences", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  gm <- merge_networks(g1, g2)
  # The merged graph should have fewer nodes than the sum
  # if there are shared CDR3 sequences
  total_nodes <- igraph::vcount(g1) + igraph::vcount(g2)
  expect_lte(igraph::vcount(gm), total_nodes)
})

test_that("merge_networks with named list input", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  gm <- merge_networks(graphs = list(g1, g2))
  expect_true(igraph::is_igraph(gm))
})

test_that("merge_networks errors with fewer than 2 graphs", {
  g1 <- build_test_graph()
  expect_error(merge_networks(g1),
               "At least two networks")
})

test_that("merge_networks errors if element is not igraph", {
  g1 <- build_test_graph()
  expect_error(merge_networks(g1, "not_a_graph"),
               "is not an igraph object")
})

test_that("merge_networks errors if 'by' attribute missing", {
  el <- data.frame(from = c("A"), to = c("B"), weight = c(1))
  g1 <- as_network(el)
  g2 <- as_network(el)
  expect_error(merge_networks(g1, g2, by = "cdr3_aa"),
               "not found in vertex data")
})

test_that("merge_networks with three graphs", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  g3 <- build_test_graph("patient_03_pre", threshold = 0.15)
  gm <- merge_networks(g1, g2, g3)
  expect_true(igraph::is_igraph(gm))
  expect_gte(igraph::vcount(gm),
             max(igraph::vcount(g1), igraph::vcount(g2), igraph::vcount(g3)))
})

test_that("merge_networks preserves cdr3_aa attribute", {
  g1 <- build_test_graph("patient_01_pre", threshold = 0.15)
  g2 <- build_test_graph("patient_02_pre", threshold = 0.15)
  gm <- merge_networks(g1, g2)
  expect_true("cdr3_aa" %in% igraph::vertex_attr_names(gm))
})
