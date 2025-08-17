test_that("export_graphml works correctly", {
  g <- igraph::make_graph("Zachary")
  tmp_file <- tempfile(fileext = ".graphml")

  returned_path <- export_graphml(g, path = tmp_file)

  expect_true(file.exists(tmp_file))
  expect_equal(returned_path, tmp_file)

  # Clean up
  unlink(tmp_file)
})

test_that("export_graphml handles invalid input", {
  g <- igraph::make_graph("Zachary")

  expect_error(export_graphml("not a graph", "file.graphml"), "Input must be an igraph object.")
  expect_error(export_graphml(g, 123), "`path` must be a single character string.")
})
