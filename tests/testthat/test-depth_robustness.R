# tests/testthat/test-depth_robustness.R
#
# Tests for depth/batch-effect robustness features:
#   - Sinkhorn divergence (debiasing)
#   - rarefaction to common depth
#   - Hill-number (hill_q) reweighting
#   - depth_sensitivity() diagnostic

# 3-node path graph cost: d(1,2)=1, d(2,3)=1, d(1,3)=2
path3_cost <- function() {
  matrix(c(0, 1, 2,
            1, 0, 1,
            2, 1, 0), nrow = 3, byrow = TRUE)
}

# --------------------------------------------------------------------------
# Sinkhorn divergence (debias = TRUE)
# --------------------------------------------------------------------------

test_that("debiased self-divergence is exactly 0", {
  a <- c(0.5, 0.3, 0.2)
  cost <- path3_cost()

  res <- repertoire_wasserstein(a, a, cost, method = "sinkhorn",
                                epsilon = 0.1, debias = TRUE)

  expect_equal(res$distance, 0, tolerance = 1e-8)
})

test_that("debiased self-divergence is ~0 even for high-entropy uniform mass", {
  # Raw Sinkhorn cost of a vs itself is NON-zero and grows with entropy/epsilon.
  # The divergence must remove that bias regardless of entropy.
  a <- rep(1 / 3, 3)
  cost <- path3_cost()

  raw  <- repertoire_wasserstein(a, a, cost, method = "sinkhorn",
                                 epsilon = 0.1, debias = FALSE)
  deb  <- repertoire_wasserstein(a, a, cost, method = "sinkhorn",
                                 epsilon = 0.1, debias = TRUE)

  expect_gt(raw$distance, 1e-6)          # raw cost is biased away from 0
  expect_equal(deb$distance, 0, tolerance = 1e-8)
})

test_that("debiased divergence is non-negative and below the raw cost", {
  a <- c(0.7, 0.2, 0.1)
  b <- c(0.1, 0.2, 0.7)
  cost <- path3_cost()

  raw <- repertoire_wasserstein(a, b, cost, method = "sinkhorn",
                                epsilon = 0.1, debias = FALSE)
  deb <- repertoire_wasserstein(a, b, cost, method = "sinkhorn",
                                epsilon = 0.1, debias = TRUE)

  expect_gte(deb$distance, 0)
  expect_lt(deb$distance, raw$distance)
})

test_that("debiased divergence stays symmetric", {
  a <- c(0.6, 0.3, 0.1)
  b <- c(0.1, 0.3, 0.6)
  cost <- path3_cost()

  ab <- repertoire_wasserstein(a, b, cost, method = "sinkhorn",
                               epsilon = 0.1, debias = TRUE)
  ba <- repertoire_wasserstein(b, a, cost, method = "sinkhorn",
                               epsilon = 0.1, debias = TRUE)

  expect_equal(ab$distance, ba$distance, tolerance = 1e-8)
})

test_that("cohort_ot_matrix supports debias with zero diagonal", {
  d1 <- c(0.6, 0.3, 0.1)
  d2 <- c(0.1, 0.3, 0.6)
  d3 <- rep(1 / 3, 3)
  cost <- path3_cost()

  m_raw <- as.matrix(cohort_ot_matrix(list(s1 = d1, s2 = d2, s3 = d3), cost,
                                      method = "sinkhorn", epsilon = 0.1,
                                      debias = FALSE))
  m_deb <- as.matrix(cohort_ot_matrix(list(s1 = d1, s2 = d2, s3 = d3), cost,
                                      method = "sinkhorn", epsilon = 0.1,
                                      debias = TRUE))

  expect_equal(unname(diag(m_deb)), c(0, 0, 0))
  expect_equal(m_deb, t(m_deb), tolerance = 1e-8)
  # Debiasing should shrink the (positive) off-diagonal distances
  expect_lt(m_deb["s1", "s2"], m_raw["s1", "s2"])
})

test_that("longitudinal_transport debias lowers total cost, keeps decomposition", {
  pre  <- c(0.7, 0.2, 0.1)
  post <- c(0.1, 0.2, 0.7)
  cost <- path3_cost()

  raw <- longitudinal_transport(pre, post, cost, method = "sinkhorn",
                                epsilon = 0.1, debias = FALSE)
  deb <- longitudinal_transport(pre, post, cost, method = "sinkhorn",
                                epsilon = 0.1, debias = TRUE)

  expect_lt(deb$total_cost, raw$total_cost)
  expect_gte(deb$total_cost, 0)
  # Plan-based decomposition fractions are unaffected by scalar debiasing
  expect_equal(deb$persistent_fraction, raw$persistent_fraction,
               tolerance = 1e-8)
})

# --------------------------------------------------------------------------
# rarefy_counts()
# --------------------------------------------------------------------------

test_that("rarefy_counts draws exactly `depth` items and preserves length", {
  counts <- c(50, 30, 20, 0, 5)
  out <- rarefy_counts(counts, depth = 40, seed = 1)

  expect_length(out, length(counts))
  expect_equal(sum(out), 40)
  expect_true(all(out >= 0))
  # An absent clone can never be sampled
  expect_equal(out[4], 0)
  # Subsampled counts never exceed the originals (sampling without replacement)
  expect_true(all(out <= counts))
})

test_that("rarefy_counts is reproducible with a seed", {
  counts <- c(50, 30, 20, 5)
  a <- rarefy_counts(counts, depth = 30, seed = 42)
  b <- rarefy_counts(counts, depth = 30, seed = 42)
  expect_equal(a, b)
})

test_that("rarefy_counts returns counts unchanged when depth == total", {
  counts <- c(5, 3, 2)
  expect_equal(rarefy_counts(counts, depth = 10, seed = 1), counts)
})

test_that("rarefy_counts errors when depth exceeds available counts", {
  expect_error(rarefy_counts(c(1, 2, 3), depth = 99),
               "exceeds")
})

# --------------------------------------------------------------------------
# map_repertoire_distribution(rarefy_to = ...)
# --------------------------------------------------------------------------

make_ref3 <- function() {
  vd <- data.frame(name = as.character(1:3),
                   cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
                   stringsAsFactors = FALSE)
  el <- data.frame(from = c("1", "2"), to = c("2", "3"),
                   stringsAsFactors = FALSE)
  igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)
}

test_that("map_repertoire_distribution rarefies to a target depth", {
  ref <- make_ref3()
  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
    count = c(60, 30, 10),
    stringsAsFactors = FALSE
  )

  d <- map_repertoire_distribution(patient, ref, count_col = "count",
                                   rarefy_to = 20, seed = 7)

  expect_length(d, 3)
  expect_equal(sum(d), 1.0, tolerance = 1e-10)
})

test_that("map_repertoire_distribution rarefaction is reproducible with seed", {
  ref <- make_ref3()
  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
    count = c(60, 30, 10),
    stringsAsFactors = FALSE
  )

  d1 <- map_repertoire_distribution(patient, ref, count_col = "count",
                                    rarefy_to = 20, seed = 7)
  d2 <- map_repertoire_distribution(patient, ref, count_col = "count",
                                    rarefy_to = 20, seed = 7)
  expect_equal(d1, d2)
})

test_that("rarefy_reps averaging recovers the population proportions", {
  ref <- make_ref3()
  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
    count = c(600, 300, 100),
    stringsAsFactors = FALSE
  )

  # Many reps at moderate depth should average back toward 0.6/0.3/0.1
  d <- map_repertoire_distribution(patient, ref, count_col = "count",
                                   rarefy_to = 100, rarefy_reps = 50, seed = 1)

  expect_equal(as.numeric(d), c(0.6, 0.3, 0.1), tolerance = 0.05)
})

# --------------------------------------------------------------------------
# map_repertoire_distribution(hill_q = ...)
# --------------------------------------------------------------------------

test_that("hill_q = 1 is the identity (plain relative frequencies)", {
  ref <- make_ref3()
  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
    count = c(60, 30, 10),
    stringsAsFactors = FALSE
  )

  d0 <- map_repertoire_distribution(patient, ref, count_col = "count")
  d1 <- map_repertoire_distribution(patient, ref, count_col = "count",
                                    hill_q = 1)
  expect_equal(d1, d0, tolerance = 1e-10)
})

test_that("hill_q > 1 emphasizes abundant clones and suppresses the tail", {
  ref <- make_ref3()
  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
    count = c(60, 30, 10),
    stringsAsFactors = FALSE
  )

  d1 <- map_repertoire_distribution(patient, ref, count_col = "count")
  d2 <- map_repertoire_distribution(patient, ref, count_col = "count",
                                    hill_q = 2)

  expect_equal(sum(d2), 1.0, tolerance = 1e-10)
  # Dominant clone gains weight; rare clone loses weight
  expect_gt(d2[["CASSAA"]], d1[["CASSAA"]])
  expect_lt(d2[["CASSAC"]], d1[["CASSAC"]])
  # q=2 of (0.6,0.3,0.1): p^2 = (0.36,0.09,0.01)/0.46
  expect_equal(as.numeric(d2), c(0.36, 0.09, 0.01) / 0.46, tolerance = 1e-8)
})

test_that("hill_q = 0 collapses to presence/absence over matched clones", {
  ref <- make_ref3()
  patient <- data.frame(
    cdr3_aa = c("CASSAA", "CASSAB", "CASSAC"),
    count = c(60, 30, 10),
    stringsAsFactors = FALSE
  )

  d <- map_repertoire_distribution(patient, ref, count_col = "count",
                                   hill_q = 0)
  # All three present clones get equal weight; absent clones stay 0
  expect_equal(as.numeric(d), c(1 / 3, 1 / 3, 1 / 3), tolerance = 1e-10)
})

# --------------------------------------------------------------------------
# depth_sensitivity()
# --------------------------------------------------------------------------

# Path graph of n nodes with a known cost matrix, plus a heavy-tailed patient.
make_skewed_case <- function(n = 8) {
  seqs <- paste0("CASS", LETTERS[seq_len(n)])
  vd <- data.frame(name = as.character(seq_len(n)), cdr3_aa = seqs,
                   stringsAsFactors = FALSE)
  el <- data.frame(from = as.character(seq_len(n - 1)),
                   to = as.character(2:n), stringsAsFactors = FALSE)
  g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = vd)
  cm <- compute_graph_distances(g, sparse = FALSE)
  # Two dominant clones + a rare tail
  counts <- c(200, 100, 3, 2, 2, 1, 1, 1)[seq_len(n)]
  patient <- data.frame(cdr3_aa = seqs, count = counts,
                        stringsAsFactors = FALSE)
  list(graph = g, cost = cm, patient = patient)
}

test_that("depth_sensitivity returns a tidy depth/rep/distance data.frame", {
  cs <- make_skewed_case()
  out <- depth_sensitivity(cs$patient, cs$graph, cs$cost,
                           depths = c(30, 120, 270), reps = 4,
                           count_col = "count", epsilon = 0.1, seed = 1)

  expect_s3_class(out, "data.frame")
  expect_setequal(names(out), c("depth", "rep", "distance"))
  expect_equal(nrow(out), 3 * 4)
  expect_true(all(out$distance >= 0))
  expect_true(all(out$depth %in% c(30, 120, 270)))
})

test_that("depth_sensitivity is reproducible with a seed", {
  cs <- make_skewed_case()
  a <- depth_sensitivity(cs$patient, cs$graph, cs$cost,
                         depths = c(40, 200), reps = 3,
                         count_col = "count", epsilon = 0.1, seed = 99)
  b <- depth_sensitivity(cs$patient, cs$graph, cs$cost,
                         depths = c(40, 200), reps = 3,
                         count_col = "count", epsilon = 0.1, seed = 99)
  expect_equal(a, b)
})

test_that("depth_sensitivity distance to full shrinks as depth increases", {
  cs <- make_skewed_case()
  out <- depth_sensitivity(cs$patient, cs$graph, cs$cost,
                           depths = c(30, 120, 270), reps = 10,
                           count_col = "count", epsilon = 0.1, seed = 1)

  agg <- tapply(out$distance, out$depth, mean)
  # Shallow subsample is farther from the full repertoire than a deep one
  expect_gt(agg[["30"]], agg[["270"]])
  # Slope of distance vs depth is reported and negative (converging)
  expect_true(!is.null(attr(out, "slope")))
  expect_lt(attr(out, "slope"), 0)
})

test_that("depth_sensitivity auto-generates a depth ladder when depths = NULL", {
  cs <- make_skewed_case()
  out <- depth_sensitivity(cs$patient, cs$graph, cs$cost,
                           depths = NULL, reps = 2,
                           count_col = "count", epsilon = 0.25, seed = 1)

  expect_s3_class(out, "data.frame")
  expect_gt(length(unique(out$depth)), 1)
  # Ladder stays strictly below the full matched depth (310)
  expect_true(all(out$depth < 310))
})
