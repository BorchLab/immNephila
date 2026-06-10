# test-plot.R
# Tests for plot_network(), plot_degree_distribution(),
# plot_edge_weight_distribution()

# ---------- helpers -----------------------------------------------------------
build_test_graph <- function(weight_mode = "binary", threshold = 0.15) {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  build_network(sub, weight_mode = weight_mode, threshold = threshold,
                filter_v = FALSE, verbose = FALSE)
}

# ---------- plot_network() ---------------------------------------------------
test_that("plot_network returns a ggplot object", {
  g <- build_test_graph()
  p <- plot_network(g)
  expect_s3_class(p, "gg")
})

test_that("plot_network with title", {
  g <- build_test_graph()
  p <- plot_network(g, title = "Test Network")
  expect_s3_class(p, "gg")
})

test_that("plot_network with color_by vertex attribute", {
  g <- build_test_graph(threshold = 0.15)
  # seq_length is always available
  p <- plot_network(g, color_by = "seq_length")
  expect_s3_class(p, "gg")
})

test_that("plot_network errors on invalid color_by attribute", {
  g <- build_test_graph()
  expect_error(plot_network(g, color_by = "nonexistent_attr"),
               "is not a vertex attribute")
})

test_that("plot_network errors on non-igraph", {
  expect_error(plot_network("not_a_graph"),
               "must be an igraph object")
})

test_that("plot_network with show_labels", {
  g <- build_test_graph()
  p <- plot_network(g, show_labels = TRUE)
  expect_s3_class(p, "gg")
})

test_that("plot_network with size_by = count", {
  g <- build_test_graph()
  p <- plot_network(g, size_by = "count")
  expect_s3_class(p, "gg")
})

test_that("plot_network with size_by = nonexistent uses default size", {
  g <- build_test_graph()
  p <- plot_network(g, size_by = "nonexistent_attr")
  expect_s3_class(p, "gg")
})

# ---------- plot_degree_distribution() ---------------------------------------
test_that("plot_degree_distribution returns a ggplot object", {
  g <- build_test_graph()
  p <- plot_degree_distribution(g)
  expect_s3_class(p, "gg")
})

test_that("plot_degree_distribution with log_scale = FALSE", {
  g <- build_test_graph()
  p <- plot_degree_distribution(g, log_scale = FALSE)
  expect_s3_class(p, "gg")
})

test_that("plot_degree_distribution with title", {
  g <- build_test_graph()
  p <- plot_degree_distribution(g, title = "Degree Dist")
  expect_s3_class(p, "gg")
})

test_that("plot_degree_distribution errors on non-igraph", {
  expect_error(plot_degree_distribution("not_a_graph"),
               "must be an igraph object")
})

# ---------- plot_edge_weight_distribution() ----------------------------------
test_that("plot_edge_weight_distribution returns ggplot for weighted network", {
  g <- build_test_graph(weight_mode = "weighted", threshold = 0.15)
  p <- plot_edge_weight_distribution(g)
  expect_s3_class(p, "gg")
})

test_that("plot_edge_weight_distribution warns on binary network", {
  g <- build_test_graph(weight_mode = "binary", threshold = 0.15)
  expect_warning(plot_edge_weight_distribution(g), "binary network")
})

test_that("plot_edge_weight_distribution with custom bins and title", {
  g <- build_test_graph(weight_mode = "weighted", threshold = 0.15)
  p <- plot_edge_weight_distribution(g, bins = 20, title = "Weights")
  expect_s3_class(p, "gg")
})

test_that("plot_edge_weight_distribution errors on non-igraph", {
  expect_error(plot_edge_weight_distribution("not_a_graph"),
               "must be an igraph object")
})

test_that("plot_edge_weight_distribution warns on graph with no weights", {
  g <- igraph::make_empty_graph(n = 3, directed = FALSE)
  expect_warning(plot_edge_weight_distribution(g), "No edge weights")
})

# ---------- plot_depth_sensitivity() -----------------------------------------
make_ds_df <- function() {
  df <- data.frame(
    depth    = rep(c(30, 60, 90), each = 3),
    rep      = rep(1:3, times = 3),
    distance = c(3.1, 3.0, 3.2, 2.0, 1.9, 2.1, 1.0, 0.9, 1.1)
  )
  attr(df, "slope") <- -0.035
  attr(df, "full_depth") <- 100
  df
}

test_that("plot_depth_sensitivity returns a ggplot object", {
  p <- plot_depth_sensitivity(make_ds_df())
  expect_s3_class(p, "gg")
})

test_that("plot_depth_sensitivity with title", {
  p <- plot_depth_sensitivity(make_ds_df(), title = "Depth sensitivity")
  expect_s3_class(p, "gg")
})

test_that("plot_depth_sensitivity errors on missing columns", {
  bad <- data.frame(depth = 1:3, value = 1:3)
  expect_error(plot_depth_sensitivity(bad), "depth.*rep.*distance|columns")
})

test_that("plot_depth_sensitivity errors on non-data.frame", {
  expect_error(plot_depth_sensitivity(list(a = 1)), "data.frame")
})
