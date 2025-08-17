test_that("build_multilayer_network input validation works", {
  expect_error(build_multilayer_network(x = "not a data frame"), "`x` must be a data frame.")

  data("immNephelia_example")
  expect_error(build_multilayer_network(x = immNephelia_example, tcr_col = "nonexistent_col"), "`tcr_col` not found in `x`.")
})

test_that("build_multilayer_network with edit distance works", {
  data("immNephelia_example")
  g <- build_multilayer_network(
    x = immNephelia_example,
    tcr_col = "TCR_beta",
    layers = "tcr_tcr",
    weights = "edit",
    thresholds = list(edit = 4) # Corrected threshold to create an edge
  )

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::vcount(g), 2) # 2 unique TCRs
  expect_equal(igraph::ecount(g), 1)
})

test_that("build_multilayer_network with motif works", {
  data("immNephelia_example")
  g <- build_multilayer_network(
    x = immNephelia_example,
    tcr_col = "TCR_beta",
    layers = "tcr_tcr",
    weights = "motif"
  )

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::ecount(g), 1)
})

test_that("build_multilayer_network with aa_property works", {
  data("immNephelia_example")
  g <- build_multilayer_network(
    x = immNephelia_example,
    tcr_col = "TCR_beta",
    layers = "tcr_tcr",
    weights = "aa_property",
    thresholds = list(aa_property = 0.5)
  )

  expect_true(igraph::is_igraph(g))
  expect_true(igraph::ecount(g) > 0)
})

test_that("build_multilayer_network handles empty graph creation", {
    data("immNephelia_example")
    g <- build_multilayer_network(
        x = immNephelia_example,
        tcr_col = "TCR_beta",
        layers = "tcr_tcr",
        weights = "edit",
        thresholds = list(edit = 1) # This threshold should not create edges
    )
    expect_true(igraph::is_igraph(g))
    expect_equal(igraph::ecount(g), 0)
})

test_that("build_multilayer_network with tcr_hla layer works", {
  data("immNephelia_example")
  g <- build_multilayer_network(
    x = immNephelia_example,
    layers = "tcr_hla"
  )

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::vcount(g), 4) # 2 unique TCRs, 2 unique HLAs
  expect_equal(igraph::ecount(g), 3)
  expect_true("TCR" %in% igraph::V(g)$type)
  expect_true("HLA" %in% igraph::V(g)$type)
})

test_that("build_multilayer_network with tcr_pep layer works", {
  data("immNephelia_example")
  g <- build_multilayer_network(
    x = immNephelia_example,
    layers = "tcr_pep"
  )

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::vcount(g), 4) # 2 unique TCRs, 2 unique peptides
  expect_equal(igraph::ecount(g), 3)
  expect_true("TCR" %in% igraph::V(g)$type)
  expect_true("Peptide" %in% igraph::V(g)$type)
})

test_that("build_multilayer_network with multiple layers works", {
    data("immNephelia_example")
    g <- build_multilayer_network(
        x = immNephelia_example,
        layers = c("tcr_tcr", "tcr_hla"),
        weights = "edit",
        thresholds = list(edit = 4)
    )

    expect_true(igraph::is_igraph(g))
    expect_equal(igraph::vcount(g), 4) # 2 unique TCRs, 2 unique HLAs
    expect_equal(igraph::ecount(g), 4) # 1 tcr-tcr edge, 3 tcr-hla edges
})
