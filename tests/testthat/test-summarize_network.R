test_that("summarize_network works correctly", {
  g <- igraph::make_graph("Zachary")
  summary_stats <- summarize_network(g)

  expect_true(is.list(summary_stats))
  expect_equal(names(summary_stats), c("nodes", "edges", "density", "components"))
  expect_equal(summary_stats$nodes, 34)
  expect_equal(summary_stats$edges, 78)
  expect_equal(summary_stats$components, 1)
})

test_that("summarize_network handles invalid input", {
  expect_error(summarize_network("not a graph"), "Input must be an igraph object.")
})
