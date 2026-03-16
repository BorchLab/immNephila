# test-io.R
# Tests for export_graphml(), export_edge_list(), read_network()

# ---------- helpers -----------------------------------------------------------
build_test_graph <- function() {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  build_network(sub, weight_mode = "binary", threshold = 0.15,
                filter_v = FALSE, verbose = FALSE)
}

# ---------- export_graphml() -------------------------------------------------
test_that("export_graphml writes a file and returns path invisibly", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".graphml")
  on.exit(unlink(tmp), add = TRUE)
  result <- export_graphml(g, tmp)
  expect_true(file.exists(tmp))
  expect_equal(result, tmp)
  expect_gt(file.size(tmp), 0)
})

test_that("export_graphml errors on non-igraph", {
  expect_error(export_graphml("not_a_graph", tempfile()),
               "must be an igraph object")
})

test_that("export_graphml errors on non-character path", {
  g <- build_test_graph()
  expect_error(export_graphml(g, 123),
               "must be a single character string")
})

# ---------- export_edge_list() -----------------------------------------------
test_that("export_edge_list writes CSV with correct columns", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  result <- export_edge_list(g, tmp, format = "csv")
  expect_true(file.exists(tmp))
  expect_equal(result, tmp)

  # Read back and verify columns
  df <- read.csv(tmp, stringsAsFactors = FALSE)
  expect_true("from" %in% names(df))
  expect_true("to" %in% names(df))
})

test_that("export_edge_list writes TSV", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  export_edge_list(g, tmp, format = "tsv")
  expect_true(file.exists(tmp))

  # TSV should be tab-separated
  lines <- readLines(tmp, n = 2)
  expect_true(grepl("\t", lines[1]))
})

test_that("export_edge_list errors on non-igraph", {
  expect_error(export_edge_list("not_a_graph", tempfile()),
               "must be an igraph object")
})

# ---------- read_network() ---------------------------------------------------
test_that("read_network roundtrip with graphml format", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".graphml")
  on.exit(unlink(tmp), add = TRUE)
  export_graphml(g, tmp)
  g2 <- read_network(tmp, format = "graphml")
  expect_true(igraph::is_igraph(g2))
  expect_equal(igraph::vcount(g2), igraph::vcount(g))
  expect_equal(igraph::ecount(g2), igraph::ecount(g))
})

test_that("read_network roundtrip with RDS format", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(g, tmp)
  g2 <- read_network(tmp, format = "rds")
  expect_true(igraph::is_igraph(g2))
  expect_equal(igraph::vcount(g2), igraph::vcount(g))
  expect_equal(igraph::ecount(g2), igraph::ecount(g))
})

test_that("read_network roundtrip with CSV format", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  export_edge_list(g, tmp, format = "csv")
  g2 <- read_network(tmp, format = "csv")
  expect_true(igraph::is_igraph(g2))
  # CSV roundtrip preserves edges but may change vertex count
  # (isolated vertices are lost)
  expect_equal(igraph::ecount(g2), igraph::ecount(g))
})

test_that("read_network errors on missing file", {
  expect_error(read_network("/nonexistent/path.graphml", format = "graphml"),
               "File not found")
})

test_that("read_network RDS errors when file does not contain igraph", {
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(list(a = 1), tmp)
  expect_error(read_network(tmp, format = "rds"),
               "does not contain an igraph object")
})

test_that("graphml roundtrip preserves vertex attributes", {
  g <- build_test_graph()
  tmp <- tempfile(fileext = ".graphml")
  on.exit(unlink(tmp), add = TRUE)
  export_graphml(g, tmp)
  g2 <- read_network(tmp, format = "graphml")
  # Vertex attribute names should be preserved
  original_attrs <- sort(igraph::vertex_attr_names(g))
  roundtrip_attrs <- sort(igraph::vertex_attr_names(g2))
  expect_true(all(original_attrs %in% roundtrip_attrs))
})

test_that("graphml roundtrip preserves edge weights", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "weighted", threshold = 0.15,
                     filter_v = FALSE, verbose = FALSE)
  tmp <- tempfile(fileext = ".graphml")
  on.exit(unlink(tmp), add = TRUE)
  export_graphml(g, tmp)
  g2 <- read_network(tmp, format = "graphml")
  if (igraph::ecount(g) > 0) {
    expect_equal(sort(igraph::E(g)$weight),
                 sort(igraph::E(g2)$weight), tolerance = 1e-6)
  }
})
