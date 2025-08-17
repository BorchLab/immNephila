test_that("plot_network works correctly", {
  g <- igraph::make_graph("Zachary")
  igraph::V(g)$type <- "Person"
  igraph::E(g)$layer <- "friendship"
  igraph::E(g)$type <- "friends"
  igraph::E(g)$weight <- 1

  p <- plot_network(g, layer = "friendship")

  expect_true(ggplot2::is.ggplot(p))
})

test_that("plot_network handles missing layer", {
  g <- igraph::make_graph("Zachary")
  p <- plot_network(g, layer = "nonexistent_layer")

  expect_null(p)
})

test_that("plot_network handles invalid input", {
  expect_error(plot_network("not a graph"), "Input must be an igraph object.")
})
