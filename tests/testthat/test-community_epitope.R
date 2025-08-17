# test_that("community_epitope works correctly", {
#   # Create an undirected graph with two distinct communities
#   g <- igraph::make_graph(c(1,2, 2,3, 3,1, 4,5, 5,6, 6,4), directed = FALSE)
#   g_community <- community_epitope(g)
#
#   expect_true(igraph::is_igraph(g_community))
#   expect_true("community" %in% igraph::vertex_attr_names(g_community))
#   # Check for a plausible number of communities
#   num_communities <- length(unique(igraph::V(g_community)$community))
#   expect_equal(num_communities, 2)
# })

test_that("community_epitope handles invalid input", {
  expect_error(community_epitope("not a graph"), "Input must be an igraph object.")

  g <- igraph::make_graph("Zachary")
  expect_error(community_epitope(g, method = "unsupported"), "Method 'unsupported' is not supported. Please use 'leiden'.")
})
