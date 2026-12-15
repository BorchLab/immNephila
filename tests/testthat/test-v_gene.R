# V gene vocabulary: normalisation, the overlap diagnostic, and the silent
# 0.0 match rate that motivated both.

test_that("padding and alleles are removed, real zeros are not", {
  # Two writings of the same genes must collapse to one string
  imgt <- c("TRBV9-1", "TRBV2-1", "TRBV20-1", "TRBV10-3")
  adaptive <- c("TRBV09-01", "TRBV02-01", "TRBV20-01*01", "TRBV10-03")
  expect_identical(normalize_v_gene(imgt), normalize_v_gene(adaptive))

  # A zero that is not padding survives
  expect_equal(normalize_v_gene("TRBV10-3"), "TRBV10-3")
  expect_equal(normalize_v_gene("TRBV1-10"), "TRBV1-10")

  # Allele suffix
  expect_equal(normalize_v_gene("TRBV20-1*01"), "TRBV20-1")
  expect_equal(normalize_v_gene("TRBV20-1*01", drop_allele = FALSE),
               "TRBV20-1*01")

  # Case and whitespace
  expect_equal(normalize_v_gene("  trbv07-09 "), "TRBV7-9")
})

test_that("normalisation never merges two different genes", {
  # TRBV9 and TRBV9-1 are different genes
  expect_false(identical(normalize_v_gene("TRBV9"),
                         normalize_v_gene("TRBV9-1")))
  expect_false(identical(normalize_v_gene("TRBV2"),
                         normalize_v_gene("TRBV2-1")))
})

test_that("normalize_v_gene is idempotent and NA-preserving", {
  x <- c("TRBV02-01", "TRBV9-1", "TRAV29/DV5", "TRBV06-02/06-03",
         NA_character_, "trbv20-01*03")
  once <- normalize_v_gene(x)
  expect_identical(normalize_v_gene(once), once)
  expect_true(is.na(once[5]))
  expect_equal(length(normalize_v_gene(character(0))), 0L)
})

test_that("dual-locus IMGT names survive every ambiguous setting", {
  # These five slashes are part of the gene's name, not an ambiguous call.
  dual <- c("TRAV14/DV4", "TRAV23/DV6", "TRAV29/DV5", "TRAV36/DV7",
            "TRAV38-2/DV8")
  for (mode in c("first", "drop", "keep")) {
    expect_identical(normalize_v_gene(dual, ambiguous = mode), dual,
                     info = mode)
  }
})

test_that("an ambiguous call resolves three ways", {
  amb <- "TRBV06-02/06-03"
  expect_equal(normalize_v_gene(amb, ambiguous = "first"), "TRBV6-2")
  expect_true(is.na(normalize_v_gene(amb, ambiguous = "drop")))
  expect_equal(normalize_v_gene(amb, ambiguous = "keep"), "TRBV6-2/6-3")
})

test_that("v_vocabulary_overlap reports the recoverable gap", {
  ov <- v_vocabulary_overlap(c("TRBV9-1", "TRBV2-1"),
                             c("TRBV09-01", "TRBV02-01"))
  expect_equal(ov$jaccard_raw, 0)
  expect_equal(ov$jaccard_normalized, 1)
  expect_equal(ov$recoverable, 2)

  same <- v_vocabulary_overlap(c("TRBV9-1"), c("TRBV9-1"))
  expect_equal(same$jaccard_raw, 1)
  expect_equal(same$recoverable, 0)
})

test_that("a mismatched V vocabulary warns and normalize_v recovers it", {
  seqs <- c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF",
            "CASRLGQAYF", "CASSPGQAYF")
  ref <- data.frame(
    cdr3_aa = seqs,
    v_gene = c("TRBV9-1", "TRBV2-1", "TRBV20-1", "TRBV9-1", "TRBV2-1"),
    sample_id = "s1", count = 1
  )
  rg <- suppressWarnings(
    build_reference_graph(ref, threshold = 0.2, verbose = FALSE)
  )

  # The same clonotypes, written Adaptive-style. Raw matching finds nothing.
  pat <- data.frame(
    cdr3_aa = seqs,
    v_gene = c("TRBV09-01", "TRBV02-01", "TRBV20-01",
               "TRBV09-01", "TRBV02-01"),
    count = c(5, 4, 3, 2, 1)
  )
  expect_warning(
    try(map_repertoire_distribution(pat, rg), silent = TRUE),
    "barely intersect"
  )

  # normalize_v = TRUE recovers every clonotype
  d <- suppressWarnings(
    map_repertoire_distribution(pat, rg, normalize_v = TRUE)
  )
  expect_equal(attr(d, "frac_unmatched"), 0)
  expect_equal(attr(d, "n_matched"), length(seqs))
})

test_that("normalize_v is inert when both sides share a vocabulary", {
  seqs <- c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF")
  ref <- data.frame(cdr3_aa = seqs, v_gene = "TRBV9-1",
                    sample_id = "s1", count = 1)
  rg <- suppressWarnings(
    build_reference_graph(ref, threshold = 0.2, verbose = FALSE)
  )
  pat <- data.frame(cdr3_aa = seqs, v_gene = "TRBV9-1", count = c(3, 2, 1))

  expect_silent(d0 <- map_repertoire_distribution(pat, rg))
  d1 <- map_repertoire_distribution(pat, rg, normalize_v = TRUE)
  expect_equal(as.numeric(d0), as.numeric(d1))
})

test_that("normalize_v merges V blocks that padding had split", {
  # Raw names make one gene into two blocks, between which no edge can
  # exist. This is the failure in miniature.
  df <- data.frame(
    cdr3_aa = c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF", "CASRLGQAYF"),
    v_gene = c("TRBV09-01", "TRBV9-1", "TRBV02-01", "TRBV2-1"),
    count = 1
  )
  g0 <- suppressWarnings(
    build_network(df, threshold = 0.2, verbose = FALSE)
  )
  g1 <- build_network(df, threshold = 0.2, verbose = FALSE,
                      normalize_v = TRUE)

  expect_equal(length(unique(igraph::V(g0)$v_gene)), 4)
  expect_equal(length(unique(igraph::V(g1)$v_gene)), 2)
  expect_gt(igraph::ecount(g1), igraph::ecount(g0))
  expect_false(igraph::graph_attr(g0, "v_normalized"))
  expect_true(igraph::graph_attr(g1, "v_normalized"))
})

test_that("validate_reference_graph reads the provenance stamp", {
  ref <- data.frame(
    cdr3_aa = c("CASSLGQAYF", "CASSLGQAYW"),
    v_gene = c("TRBV9-1", "TRBV2-1"),
    sample_id = "s1", count = 1
  )
  rg <- suppressWarnings(
    build_reference_graph(ref, threshold = 0.2, verbose = FALSE)
  )
  expect_true(validate_reference_graph(rg))
  expect_equal(igraph::graph_attr(rg, "samples_key"), "cdr3_aa+v_gene")

  stale <- igraph::delete_graph_attr(rg, "samples_key")
  expect_warning(validate_reference_graph(stale), "no `samples_key` stamp")
  expect_error(validate_reference_graph(stale, action = "error"),
               "no `samples_key` stamp")
})


test_that("the vocabulary check is aware of normalize_v", {
  ref <- data.frame(
    cdr3_aa = c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF", "CASRLGQAYF",
                "CASRLGQAYW"),
    v_gene = c("TRBV9-1", "TRBV9-1", "TRBV2-1", "TRBV2-1", "TRBV2-1"),
    sample_id = rep(c("s1", "s2"), length.out = 5), count = 1
  )
  pat <- data.frame(
    cdr3_aa = c("CASSLGQAYF", "CASSLGQAYW", "CASRLGQAYF"),
    v_gene = c("TRBV09-01", "TRBV09-01", "TRBV02-01"),
    count = c(10, 5, 3)
  )
  rg <- suppressWarnings(
    build_reference_graph(ref, threshold = 0.2, verbose = FALSE)
  )

  # Raw: names the remedy, then refuses rather than returning all zeros.
  expect_warning(
    try(map_repertoire_distribution(pat, rg, count_col = "count"),
        silent = TRUE),
    "normalize_v = TRUE"
  )

  # Normalised: recovers everything, and says nothing, because the advice the
  # raw message gives has already been taken.
  expect_silent(
    d <- map_repertoire_distribution(pat, rg, count_col = "count",
                                     normalize_v = TRUE)
  )
  expect_equal(attr(d, "frac_unmatched"), 0)
  expect_equal(attr(d, "mass_unmatched"), 0)

  # A gap normalisation cannot close is still reported, with different advice.
  pat2 <- pat
  pat2$v_gene <- c("IGHV1-2", "IGHV1-2", "IGHV3-7")
  expect_warning(
    try(map_repertoire_distribution(pat2, rg, count_col = "count",
                                    normalize_v = TRUE), silent = TRUE),
    "still barely intersect after normalisation"
  )
})


test_that("an Adaptive TCRB locus prefix normalises onto the IMGT form", {
  # TCRBV20-01 and TRBV20-1 are one gene written two ways. Before this rule
  # they matched nothing at all, which a projection reports as a result
  # rather than as a naming mismatch.
  imgt      <- c("TRBV9-1",  "TRBV2-1",  "TRBV20-1",     "TRBV10-3")
  immunoseq <- c("TCRBV09-01", "TCRBV02-01", "TCRBV20-01*01", "TCRBV10-03")
  expect_identical(normalize_v_gene(immunoseq), normalize_v_gene(imgt))

  # All four loci and all three segment types
  expect_identical(normalize_v_gene("TCRAV13-01"), "TRAV13-1")
  expect_identical(normalize_v_gene("TCRBJ02-01"), "TRBJ2-1")
  expect_identical(normalize_v_gene("TCRBD01-01"), "TRBD1-1")
  expect_identical(normalize_v_gene("TCRGV09"),    "TRGV9")
  expect_identical(normalize_v_gene("TCRDV02"),    "TRDV2")
})

test_that("the prefix rule fires only on a locus and segment letter", {
  # Nothing else beginning with TCR is rewritten, and the rule is anchored, so
  # a TCR appearing later in a string is left alone.
  expect_identical(normalize_v_gene("TCRZV01"), "TCRZV1")
  expect_identical(normalize_v_gene("TCRBX01"), "TCRBX1")
  expect_identical(normalize_v_gene("TCR"), "TCR")
  expect_identical(normalize_v_gene("XTCRBV01"), "XTCRBV1")
})

test_that("a comma tie is an ambiguous call in every mode", {
  # Adaptive writes ambiguity with a comma and the full name on each side. A
  # comma never appears inside a single gene name, so there is no dual-locus
  # exception to check for.
  expect_identical(
    normalize_v_gene("TCRBV12-03,TCRBV12-04", ambiguous = "first"),
    "TRBV12-3")
  expect_true(is.na(
    normalize_v_gene("TCRBV12-03,TCRBV12-04", ambiguous = "drop")))
  expect_identical(
    normalize_v_gene("TCRBV12-03,TCRBV12-04", ambiguous = "keep"),
    "TRBV12-3,TCRBV12-4")
})

test_that("a dual-locus name survives the new rules untouched", {
  # The five TRA/TRD shared genes carry a slash followed by a letter and must
  # still come back whole under every setting, comma rule or not.
  dual <- c("TRAV14/DV4", "TRAV23/DV6", "TRAV29/DV5", "TRAV36/DV7",
            "TRAV38-2/DV8")
  for (a in c("first", "drop", "keep")) {
    expect_identical(normalize_v_gene(dual, ambiguous = a), dual, label = a)
  }
})

test_that("the new rules leave a clean IMGT vocabulary unchanged", {
  # The regression that matters: every number in the analysis was computed on
  # IMGT-style TRBV names, so those must normalise to exactly themselves.
  data(nephila_example)
  v <- sort(unique(nephila_example$v_gene))
  expect_identical(normalize_v_gene(v), v)
})
