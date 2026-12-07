# test-vgene_key_attribution.R
# Regression tests for (sequence, V gene) composite-key attribution.
#
# With filter_v = TRUE a reference graph is a disjoint union of V blocks and
# carries one vertex per (cdr3_aa, v_gene) pair. Earlier versions matched on
# cdr3_aa alone, which broadcast the first V-variant's row across every
# V-variant of a multi-V CDR3. On a real cohort map that corrupted the
# `samples` attribute of 11.78% of nodes, covering 30.73% of count mass, and
# deposited projected mass in the wrong V block.

# ---------- fixture -----------------------------------------------------------
# "CASSLGQAYF" carries two V genes that come from two DIFFERENT patients.
# Correct attribution gives each node its own patient. Broadcasting gives
# both nodes the same patient.
make_multi_v_cohort <- function() {
  data.frame(
    cdr3_aa   = c("CASSLGQAYF", "CASSLGQAYF",
                  "CASSLGQAYW", "CASSLGQAYE",
                  "CASSPQRTVF", "CASSPQRTVW"),
    v_gene    = c("TRBV5-1",    "TRBV20-1",
                  "TRBV5-1",    "TRBV20-1",
                  "TRBV5-1",    "TRBV20-1"),
    count     = c(10L, 20L, 5L, 7L, 3L, 4L),
    sample_id = c("patient_A",  "patient_B",
                  "patient_A",  "patient_B",
                  "patient_A",  "patient_B"),
    stringsAsFactors = FALSE
  )
}

ref_multi_v <- function(filter_v = TRUE) {
  build_reference_graph(
    make_multi_v_cohort(),
    seq_col     = "cdr3_aa",
    v_col       = "v_gene",
    sample_col  = "sample_id",
    count_col   = "count",
    method      = "normalized_levenshtein",
    threshold   = 0.25,
    weight_mode = "weighted",
    filter_v    = filter_v,
    verbose     = FALSE
  )
}

node_samples <- function(g, seq, v) {
  idx <- which(igraph::V(g)$cdr3_aa == seq & igraph::V(g)$v_gene == v)
  expect_length(idx, 1L)
  sort(unique(unlist(igraph::V(g)$samples[idx], use.names = FALSE)))
}

# ===== samples attribution ====================================================

test_that("filter_v = TRUE gives each V-variant its own sample set", {
  g <- ref_multi_v(filter_v = TRUE)

  # The multi-V CDR3: one node per V gene, each from a single distinct patient.
  expect_equal(node_samples(g, "CASSLGQAYF", "TRBV5-1"),  "patient_A")
  expect_equal(node_samples(g, "CASSLGQAYF", "TRBV20-1"), "patient_B")

  # Single-V controls stay correct.
  expect_equal(node_samples(g, "CASSLGQAYW", "TRBV5-1"),  "patient_A")
  expect_equal(node_samples(g, "CASSLGQAYE", "TRBV20-1"), "patient_B")
})

test_that("no V-variant pair of a multi-V CDR3 shares an identical sample set", {
  g <- ref_multi_v(filter_v = TRUE)
  key <- paste(igraph::V(g)$cdr3_aa, igraph::V(g)$v_gene, sep = "\r")
  expect_equal(anyDuplicated(key), 0L)

  s_a <- node_samples(g, "CASSLGQAYF", "TRBV5-1")
  s_b <- node_samples(g, "CASSLGQAYF", "TRBV20-1")
  expect_false(identical(s_a, s_b))
})

test_that("filter_v = FALSE pools V genes and unions the sample sets", {
  g <- ref_multi_v(filter_v = FALSE)
  idx <- which(igraph::V(g)$cdr3_aa == "CASSLGQAYF")
  expect_length(idx, 1L)
  expect_setequal(
    unlist(igraph::V(g)$samples[idx], use.names = FALSE),
    c("patient_A", "patient_B")
  )
})

# ===== map_repertoire_distribution ============================================

test_that("projection deposits mass on the matching V-variant node", {
  g <- ref_multi_v(filter_v = TRUE)

  pat <- data.frame(
    cdr3_aa = "CASSLGQAYF",
    v_gene  = "TRBV20-1",
    count   = 100L,
    stringsAsFactors = FALSE
  )
  d <- map_repertoire_distribution(
    pat, g, seq_col = "cdr3_aa", v_col = "v_gene", count_col = "count"
  )

  i20 <- which(igraph::V(g)$cdr3_aa == "CASSLGQAYF" &
                 igraph::V(g)$v_gene == "TRBV20-1")
  i5  <- which(igraph::V(g)$cdr3_aa == "CASSLGQAYF" &
                 igraph::V(g)$v_gene == "TRBV5-1")

  expect_equal(unname(d[i20]), 1)
  expect_equal(unname(d[i5]),  0)
})

test_that("a (cdr3, V) pair absent from the reference counts as unmatched", {
  g <- ref_multi_v(filter_v = TRUE)

  # Row 1 is in the reference. Row 2 has a V gene that is not, so matching on
  # cdr3_aa alone would wrongly call it matched.
  pat <- data.frame(
    cdr3_aa = c("CASSLGQAYF", "CASSLGQAYF"),
    v_gene  = c("TRBV20-1",   "TRBV9-1"),
    count   = c(50L, 50L),
    stringsAsFactors = FALSE
  )
  d <- suppressWarnings(map_repertoire_distribution(
    pat, g, seq_col = "cdr3_aa", v_col = "v_gene", count_col = "count"
  ))

  expect_equal(attr(d, "frac_unmatched"), 0.5)
  expect_equal(attr(d, "mass_unmatched"), 0.5)
  expect_equal(attr(d, "n_matched"), 1L)
})

test_that("projection falls back to sequence-only when the ref has no v_gene", {
  g <- ref_multi_v(filter_v = FALSE)
  expect_false("v_gene" %in% igraph::vertex_attr_names(g))

  pat <- data.frame(
    cdr3_aa = "CASSLGQAYF", v_gene = "TRBV9-1", count = 10L,
    stringsAsFactors = FALSE
  )
  d <- map_repertoire_distribution(
    pat, g, seq_col = "cdr3_aa", v_col = "v_gene", count_col = "count"
  )
  expect_equal(attr(d, "frac_unmatched"), 0)
})

# ===== paired reference =======================================================

test_that("paired reference unions samples over the beta key", {
  # Two alpha variants share one beta node, and they come from two patients.
  co <- data.frame(
    cdr3_aa_beta  = c("CASSLGQ", "CASSLGQ", "CASSFGQ"),
    v_gene_beta   = c("TRBV5-1", "TRBV5-1", "TRBV5-1"),
    cdr3_aa_alpha = c("CAVDAGN", "CAGSTYQ", "CAVDAGN"),
    v_gene_alpha  = c("TRAV1-2", "TRAV12-1", "TRAV1-2"),
    count         = c(5L, 50L, 3L),
    sample_id     = c("patient_A", "patient_B", "patient_A"),
    stringsAsFactors = FALSE
  )
  g <- build_reference_graph(
    co,
    seq_col       = "cdr3_aa_beta",
    v_col         = "v_gene_beta",
    seq_col_alpha = "cdr3_aa_alpha",
    v_col_alpha   = "v_gene_alpha",
    sample_col    = "sample_id",
    count_col     = "count",
    method        = "normalized_levenshtein",
    threshold     = 0.3,
    threshold_alpha = 0.3,
    lambda        = 0.2,
    weight_mode   = "weighted",
    filter_v      = TRUE,
    verbose       = FALSE
  )

  idx <- which(igraph::V(g)$cdr3_aa == "CASSLGQ")
  expect_length(idx, 1L)

  # Both patients contributed to this beta node, so both must appear.
  expect_setequal(
    unlist(igraph::V(g)$samples[idx], use.names = FALSE),
    c("patient_A", "patient_B")
  )
  # The representative alpha is the most abundant variant, not an arbitrary row.
  expect_equal(igraph::V(g)$cdr3_aa_alpha[idx], "CAGSTYQ")
  expect_equal(igraph::V(g)$v_gene_alpha[idx], "TRAV12-1")
})
