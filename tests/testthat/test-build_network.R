# test-build_network.R
# Tests for build_network(), build_edge_list(), as_network(), as_edge_list()

# ---------- helpers -----------------------------------------------------------
make_small_df <- function() {

  data.frame(
    cdr3_aa   = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY", "CASSLGQ"),
    v_gene    = c("TRBV5-1", "TRBV5-1", "TRBV5-1", "TRBV7-2", "TRBV5-1"),
    count     = c(10L, 5L, 3L, 1L, 7L),
    sample_id = rep("s1", 5),
    stringsAsFactors = FALSE
  )
}

# ---------- build_edge_list() ------------------------------------------------
test_that("build_edge_list returns expected structure", {
  seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY")
  el <- build_edge_list(seqs, threshold = 0.3,
                        method = "normalized_levenshtein",
                        weight_mode = "weighted")
  expect_s3_class(el, "data.table")
  expect_true(all(c("from", "to", "distance", "weight") %in% names(el)))
  # At least CASSLGQ/CASSLGR should be connected (1 substitution in 7 chars)
  expect_gt(nrow(el), 0)
})

test_that("build_edge_list binary mode sets all weights to 1", {
  seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ")
  el <- build_edge_list(seqs, threshold = 0.3,
                        method = "normalized_levenshtein",
                        weight_mode = "binary")
  if (nrow(el) > 0) {
    expect_true(all(el$weight == 1))
  }
})

test_that("build_edge_list weighted mode gives weight = 1 - distance", {
  seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ")
  el <- build_edge_list(seqs, threshold = 0.3,
                        method = "normalized_levenshtein",
                        weight_mode = "weighted")
  if (nrow(el) > 0) {
    expect_equal(el$weight, 1 - el$distance, tolerance = 1e-10)
    expect_true(all(el$weight >= 0))
    expect_true(all(el$weight <= 1))
  }
})

test_that("build_edge_list returns empty data.table for empty input", {
  el <- build_edge_list(character(0), threshold = 0.3)
  expect_s3_class(el, "data.table")
  expect_equal(nrow(el), 0)
  expect_true("from" %in% names(el))
  expect_true("to" %in% names(el))
})

test_that("build_edge_list returns no edges for single sequence", {
  el <- build_edge_list("CASSLGQ", threshold = 0.3)
  expect_equal(nrow(el), 0)
})

test_that("build_edge_list canonical ordering (from < to)", {
  seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ")
  el <- build_edge_list(seqs, threshold = 0.5,
                        method = "normalized_levenshtein")
  if (nrow(el) > 0) {
    expect_true(all(el$from <= el$to))
  }
})

test_that("build_edge_list self_loops = FALSE excludes self-loops", {
  seqs <- c("CASSLGQ", "CASSLGR")
  el <- build_edge_list(seqs, threshold = 0.3, self_loops = FALSE)
  if (nrow(el) > 0) {
    expect_true(all(el$from != el$to))
  }
})

test_that("build_edge_list return_distances = FALSE omits distance column", {
  seqs <- c("CASSLGQ", "CASSLGR", "CASSFGQ")
  el <- build_edge_list(seqs, threshold = 0.3, return_distances = FALSE)
  expect_false("distance" %in% names(el))
})

test_that("build_edge_list with v_gene filtering", {
  seqs   <- c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY")
  vgenes <- c("TRBV5-1", "TRBV5-1", "TRBV7-2", "TRBV7-2")
  el <- build_edge_list(seqs, v_genes = vgenes, filter_v = TRUE,
                        threshold = 0.5, method = "normalized_levenshtein")
  # Only within-V-gene pairs should appear
  if (nrow(el) > 0) {
    expect_true("v_gene" %in% names(el))
    # Verify from/to indices respect V-gene grouping
    for (i in seq_len(nrow(el))) {
      expect_equal(vgenes[el$from[i]], vgenes[el$to[i]])
    }
  }
})

test_that("build_edge_list with strict threshold returns no edges for distant seqs", {
  seqs <- c("CASSLGQ", "CAXXYYY")
  el <- build_edge_list(seqs, threshold = 0.05,
                        method = "normalized_levenshtein")
  expect_equal(nrow(el), 0)
})

# ---------- as_network() / as_edge_list() ------------------------------------
test_that("as_network creates igraph from edge list", {
  el <- data.frame(from = c("A", "B"), to = c("B", "C"), weight = c(1, 1))
  g <- as_network(el)
  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::vcount(g), 3)
  expect_equal(igraph::ecount(g), 2)
  expect_false(igraph::is_directed(g))
})

test_that("as_network with vertex_data preserves attributes", {
  el <- data.frame(from = c("A", "B"), to = c("B", "C"), weight = c(1, 1))
  vd <- data.frame(name = c("A", "B", "C"), cdr3_aa = c("AAA", "BBB", "CCC"),
                    stringsAsFactors = FALSE)
  g <- as_network(el, vertex_data = vd)
  expect_equal(igraph::vertex_attr(g, "cdr3_aa"),
               c("AAA", "BBB", "CCC"))
})

test_that("as_network handles empty edge list with vertex_data", {
  el <- data.frame(from = character(0), to = character(0),
                   weight = numeric(0))
  vd <- data.frame(name = c("A", "B"), cdr3_aa = c("AA", "BB"),
                    stringsAsFactors = FALSE)
  g <- as_network(el, vertex_data = vd)
  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::vcount(g), 2)
  expect_equal(igraph::ecount(g), 0)
})

test_that("as_network handles NULL edge list", {
  g <- as_network(NULL)
  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::vcount(g), 0)
})

test_that("as_edge_list returns data.table from igraph", {
  el_in <- data.frame(from = c("A", "B"), to = c("B", "C"),
                      weight = c(0.5, 0.8))
  g <- as_network(el_in)
  el_out <- as_edge_list(g)
  expect_s3_class(el_out, "data.table")
  expect_true(all(c("from", "to") %in% names(el_out)))
  expect_equal(nrow(el_out), 2)
})

test_that("as_edge_list errors on non-igraph input", {
  expect_error(as_edge_list("not_a_graph"),
               "must be an igraph object")
})

# ---------- build_network() --------------------------------------------------
test_that("build_network runs on example data", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "binary", threshold = 0.15,
                     filter_v = FALSE, verbose = FALSE)
  expect_true(igraph::is_igraph(g))
  expect_gt(igraph::vcount(g), 0)
  # Graph attributes should be set

  expect_equal(igraph::graph_attr(g, "weight_mode"), "binary")
  expect_equal(igraph::graph_attr(g, "threshold"), 0.15)
  expect_equal(igraph::graph_attr(g, "method"), "normalized_levenshtein")
  expect_equal(igraph::graph_attr(g, "filter_v"), FALSE)
})

test_that("build_network binary mode: all edge weights are 1", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "binary", threshold = 0.15,
                     filter_v = FALSE, verbose = FALSE)
  if (igraph::ecount(g) > 0) {
    expect_true(all(igraph::E(g)$weight == 1))
  }
})

test_that("build_network weighted mode: edge weights in (0, 1]", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "weighted", threshold = 0.15,
                     filter_v = FALSE, verbose = FALSE)
  if (igraph::ecount(g) > 0) {
    w <- igraph::E(g)$weight
    expect_true(all(w > 0))
    expect_true(all(w <= 1))
  }
})

test_that("build_network creates vertex attributes", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "binary", threshold = 0.15,
                     filter_v = FALSE, verbose = FALSE)
  vattrs <- igraph::vertex_attr_names(g)
  expect_true("cdr3_aa" %in% vattrs)
  expect_true("count" %in% vattrs)
  expect_true("seq_length" %in% vattrs)
  expect_true("name" %in% vattrs)
})

test_that("build_network deduplicates identical sequences", {
  df <- make_small_df()
  # "CASSLGQ" appears twice -- should be collapsed
  g <- build_network(df, weight_mode = "binary", threshold = 0.3,
                     filter_v = FALSE, verbose = FALSE)
  n_unique <- length(unique(df$cdr3_aa))
  expect_equal(igraph::vcount(g), n_unique)
})

test_that("build_network errors on missing seq_col", {
  df <- data.frame(x = c("A", "B"))
  expect_error(build_network(df, seq_col = "cdr3_aa", filter_v = FALSE),
               "not found")
})

test_that("build_network errors on empty data", {
  df <- data.frame(cdr3_aa = character(0), v_gene = character(0))
  expect_error(build_network(df, filter_v = FALSE),
               "at least one row")
})

test_that("build_network errors on non-data.frame", {
  expect_error(build_network("not_a_df", filter_v = FALSE),
               "Unsupported input type")
})

test_that("build_network hamming method requires equal-length sequences", {
  df <- data.frame(
    cdr3_aa = c("CASSLGQ", "CASS"),
    v_gene  = c("TRBV5-1", "TRBV5-1"),
    stringsAsFactors = FALSE
  )
  expect_error(build_network(df, method = "hamming", filter_v = FALSE,
                             verbose = FALSE),
               "equal length")
})

test_that("build_network with count_col sums counts for duplicates", {
  df <- make_small_df()
  g <- build_network(df, count_col = "count", weight_mode = "binary",
                     threshold = 0.3, filter_v = FALSE, verbose = FALSE)
  # CASSLGQ appears twice with counts 10 and 7 -> collapsed count = 17
  cdr3s <- igraph::vertex_attr(g, "cdr3_aa")
  counts <- igraph::vertex_attr(g, "count")
  idx <- which(cdr3s == "CASSLGQ")
  expect_equal(counts[idx], 17)
})

test_that("build_network with filter_v = TRUE includes v_gene attribute", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "binary", threshold = 0.15,
                     filter_v = TRUE, verbose = FALSE)
  expect_true("v_gene" %in% igraph::vertex_attr_names(g))
})

test_that("build_network records n_input_sequences graph attribute", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, weight_mode = "binary", threshold = 0.15,
                     filter_v = FALSE, verbose = FALSE)
  expect_equal(igraph::graph_attr(g, "n_input_sequences"), nrow(sub))
})

test_that("build_network with higher threshold produces more edges", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g_strict <- build_network(sub, threshold = 0.05, filter_v = FALSE,
                            verbose = FALSE)
  g_loose  <- build_network(sub, threshold = 0.3, filter_v = FALSE,
                            verbose = FALSE)
  expect_lte(igraph::ecount(g_strict), igraph::ecount(g_loose))
})

# ---------- known-value distance checks --------------------------------------
test_that("build_edge_list CASSLGQ vs CASSLGR: distance = 1/7", {
  seqs <- c("CASSLGQ", "CASSLGR")
  el <- build_edge_list(seqs, threshold = 0.3,
                        method = "normalized_levenshtein",
                        weight_mode = "weighted")
  # normalized levenshtein = 1 edit / 7 characters ~ 0.1429
  expect_equal(nrow(el), 1)
  expect_equal(el$distance, 1 / 7, tolerance = 1e-4)
  expect_equal(el$weight, 1 - 1 / 7, tolerance = 1e-4)
})

# ---------- new distance metrics and parameters --------------------------------

test_that("build_edge_list works with damerau method", {
  seqs <- c("CASSLGQ", "CASSLQG", "CAXXYYY")
  el <- build_edge_list(seqs, threshold = 0.3, method = "damerau",
                        normalize = "maxlen")
  expect_true(is.data.frame(el))
  # CASSLGQ vs CASSLQG: transposition of G/Q = 1 edit, normalised 1/7
  has_pair <- nrow(el) > 0 && any(
    (el$from == 1 & el$to == 2) | (el$from == 2 & el$to == 1)
  )
  expect_true(has_pair)
})

test_that("build_edge_list normalize parameter is passed through", {
  seqs <- c("CASSLGQ", "CASSLGR")
  # With normalize = "none", raw distance = 1
  el_none <- build_edge_list(seqs, threshold = 2,
                              method = "levenshtein", normalize = "none")
  expect_equal(nrow(el_none), 1)
  expect_equal(el_none$distance, 1, tolerance = 1e-4)

  # With normalize = "maxlen", distance = 1/7
  el_norm <- build_edge_list(seqs, threshold = 1,
                              method = "levenshtein", normalize = "maxlen")
  expect_equal(nrow(el_norm), 1)
  expect_equal(el_norm$distance, 1 / 7, tolerance = 1e-4)
})

test_that("build_network filter_j parameter works", {
  df <- data.frame(
    cdr3_aa = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSFGR"),
    v_gene  = c("TRBV5-1", "TRBV5-1", "TRBV5-1", "TRBV5-1"),
    j_gene  = c("TRBJ1-1", "TRBJ1-1", "TRBJ2-1", "TRBJ2-1"),
    stringsAsFactors = FALSE
  )
  g <- build_network(df, threshold = 0.3, filter_v = FALSE,
                     filter_j = TRUE, verbose = FALSE)
  expect_true(igraph::is_igraph(g))
  # With J-gene filtering, only pairs sharing J gene can connect
  el <- igraph::as_data_frame(g, what = "edges")
  if (nrow(el) > 0) {
    j_from <- igraph::vertex_attr(g, "j_gene")[
      match(el$from, igraph::V(g)$name)
    ]
    j_to <- igraph::vertex_attr(g, "j_gene")[
      match(el$to, igraph::V(g)$name)
    ]
    expect_true(all(j_from == j_to))
  }
})

test_that("build_network stores filter_j graph attribute", {
  data(nephila_example, package = "immNephila")
  sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
  g <- build_network(sub, threshold = 0.15, filter_v = FALSE,
                     verbose = FALSE)
  expect_false(igraph::graph_attr(g, "filter_j"))
})

test_that(".resolve_immapex_params returns correct defaults", {
  r1 <- immNephila:::.resolve_immapex_params("normalized_levenshtein")
  expect_equal(r1$dist_type, "levenshtein")
  expect_equal(r1$normalize, "maxlen")

  r2 <- immNephila:::.resolve_immapex_params("levenshtein")
  expect_equal(r2$dist_type, "levenshtein")
  expect_equal(r2$normalize, "none")

  r3 <- immNephila:::.resolve_immapex_params("nw")
  expect_equal(r3$dist_type, "nw")
  expect_equal(r3$normalize, "maxlen")

  r4 <- immNephila:::.resolve_immapex_params("damerau", normalize = "length")
  expect_equal(r4$dist_type, "damerau")
  expect_equal(r4$normalize, "length")
})


# ---------------------------------------------------------------------------
# 0.99.4: one endpoint contract, and the NA-weight bug it was hiding
# ---------------------------------------------------------------------------

test_that("build_edge_list returns integer endpoints on every path", {
  seqs <- c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF",
            "CASRLGQAYF", "CASSPGQAYF")
  vg <- rep(c("TRBV20-1", "TRBV19"), length.out = length(seqs))

  for (fv in c(TRUE, FALSE)) {
    for (vgenes in list(NULL, vg)) {
      for (rd in c(TRUE, FALSE)) {
        el <- build_edge_list(seqs, v_genes = vgenes, filter_v = fv,
                              threshold = 2, method = "levenshtein",
                              return_distances = rd)
        expect_true(is.integer(el$from))
        expect_true(is.integer(el$to))
        if (nrow(el) > 0) {
          expect_true(all(el$from < el$to))
          expect_true(all(el$from >= 1L & el$to <= length(seqs)))
        }
        # v_gene present only when V blocking actually happened
        expect_equal("v_gene" %in% names(el), fv && !is.null(vgenes))
        expect_equal("distance" %in% names(el), rd)
      }
    }
  }
})

test_that("empty returns carry the same schema as populated ones", {
  seqs <- c("AAAAAAAA", "CCCCCCCC")
  vg <- c("TRBV20-1", "TRBV19")

  # no edges at an impossible threshold
  none <- build_edge_list(seqs, v_genes = vg, filter_v = FALSE,
                          threshold = 0.001)
  # zero-length input
  zero <- build_edge_list(character(0), filter_v = FALSE)

  expect_identical(names(none), names(zero))
  expect_true(is.integer(none$from), is.integer(zero$from))
  expect_equal(nrow(none), 0L)
  expect_equal(nrow(zero), 0L)
})

test_that("weighted non-normalised metrics do not return NA weights", {
  # Regression: on the ungrouped path endpoints were character, so
  # nchar(sequences[edges$from]) was a name lookup into an unnamed vector
  # and every weight came back NA. The graph then carried NA edge weights
  # and compute_graph_distances() failed with an unrelated-looking message.
  seqs <- c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF",
            "CASRLGQAYF", "CASSPGQAYF")

  for (m in c("levenshtein", "hamming", "damerau")) {
    el <- build_edge_list(seqs, filter_v = FALSE, threshold = 2,
                          method = m, weight_mode = "weighted")
    expect_false(anyNA(el$weight), info = m)
    expect_equal(
      el$weight,
      1 - el$distance / pmax(nchar(seqs[el$from]), nchar(seqs[el$to])),
      info = m
    )
    expect_true(all(el$weight >= 0), info = m)
  }
})

test_that("build_network does not produce NA edge weights", {
  df <- data.frame(
    cdr3_aa = c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF",
                "CASRLGQAYF", "CASSPGQAYF"),
    v_gene = "TRBV20-1",
    count = 1
  )
  g <- build_network(df, filter_v = FALSE, weight_mode = "weighted",
                     method = "levenshtein", threshold = 2, verbose = FALSE)
  expect_false(anyNA(igraph::E(g)$weight))
  expect_true(all(igraph::E(g)$weight > 0))
  # the downstream failure this caused
  expect_silent(compute_graph_distances(g))
})


# ---------------------------------------------------------------------------
# 0.99.4: explicit blocking via block_by
# ---------------------------------------------------------------------------

test_that("block_by reproduces the v_genes blocking hack exactly", {
  seqs <- c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQAY", "CASSLGQAYFF",
            "CASRLGQAYF")
  len <- nchar(seqs)

  # Passing a non-V vector as `v_genes` blocked by that vector, undocumented.
  # `block_by` is the same partition named for what it does.
  hack <- build_edge_list(seqs, v_genes = as.character(len), filter_v = TRUE,
                          threshold = 0.2)
  blk <- build_edge_list(seqs, block_by = len, threshold = 0.2)

  expect_equal(hack[order(from, to), list(from, to)],
               blk[order(from, to), list(from, to)])
  # and the labelling column says `block`, not `v_gene`
  expect_true("block" %in% names(blk))
  expect_false("v_gene" %in% names(blk))
  expect_true(is.integer(blk$from) && is.integer(blk$to))
})

test_that("a list of block_by vectors unions the passes", {
  seqs <- c("CASSLGQAY", "CASSLGQAYF", "CASSLGQAYW", "CASSLGQAYFF")
  len <- nchar(seqs)

  exact <- build_edge_list(seqs, block_by = len, threshold = 0.2)
  # len and len - 1L give the SAME partition: a constant shift is not a band.
  shifted <- build_edge_list(seqs, block_by = list(len, len - 1L),
                             threshold = 0.2)
  expect_equal(nrow(shifted), nrow(exact))

  # The halving pair is a real band: it admits one indel.
  band <- build_edge_list(seqs,
                          block_by = list(len %/% 2L, (len + 1L) %/% 2L),
                          threshold = 0.2)
  expect_gt(nrow(band), nrow(exact))
  expect_equal(anyDuplicated(band[, list(from, to)]), 0L)
  expect_true(all(band$from < band$to))

  # It covers every pair whose lengths differ by at most 1, and no more.
  unblocked <- build_edge_list(seqs, filter_v = FALSE, threshold = 0.2)
  near <- unblocked[abs(nchar(seqs[from]) - nchar(seqs[to])) <= 1]
  expect_equal(nrow(band), nrow(near))
})

test_that("block_by validates its length", {
  seqs <- c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQAY")
  expect_error(build_edge_list(seqs, block_by = 1:2), "one entry per sequence")
  expect_error(build_edge_list(seqs, block_by = list(nchar(seqs), 1:2)),
               "element 2")
})
