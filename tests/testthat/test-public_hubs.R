test_that("public_hubs works correctly", {
  g <- igraph::make_star(10, mode = "undirected")
  hubs <- public_hubs(g, min_degree = 5)

  expect_true(is.data.frame(hubs))
  expect_equal(nrow(hubs), 1)
  expect_equal(hubs$name, "1")
  expect_equal(hubs$degree, 9)
})

test_that("public_hubs returns empty data frame when no hubs are found", {
  g <- igraph::make_ring(10)
  hubs <- public_hubs(g, min_degree = 3)

  expect_true(is.data.frame(hubs))
  expect_equal(nrow(hubs), 0)
})

test_that("public_hubs handles invalid input", {
  expect_error(public_hubs("not a graph", 1), "Input must be an igraph object.")

  g <- igraph::make_graph("Zachary")
  expect_error(public_hubs(g, "not a number"), "`min_degree` must be a single non-negative number.")
  expect_error(public_hubs(g, -1), "`min_degree` must be a single non-negative number.")
})
