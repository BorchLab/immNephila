# tests/testthat/test-input.R
# Tests for .extract_input(), .standardize_colnames(), .needs_extraction()

# --------------------------------------------------------------------------
# .standardize_colnames()
# --------------------------------------------------------------------------

test_that(".standardize_colnames maps immApex getIR column names", {
    df <- data.frame(
        cdr3_aa = c("CASSF", "CASSG"),
        v = c("TRBV5-1", "TRBV6-1"),
        j = c("TRBJ1-1", "TRBJ2-1"),
        barcode = c("ACGT", "TGCA"),
        stringsAsFactors = FALSE
    )
    out <- immNephila:::.standardize_colnames(df)
    expect_true("v_gene" %in% names(out))
    expect_true("j_gene" %in% names(out))
    expect_true("cdr3_aa" %in% names(out))
    expect_equal(out$v_gene, c("TRBV5-1", "TRBV6-1"))
})

test_that(".standardize_colnames maps scRepertoire column names", {
    df <- data.frame(
        CDR3b = c("CASSF", "CASSG"),
        TRBV = c("TRBV5-1", "TRBV6-1"),
        sample.id = c("S1", "S2"),
        stringsAsFactors = FALSE
    )
    out <- immNephila:::.standardize_colnames(df)
    expect_true("cdr3_aa" %in% names(out))
    expect_true("v_gene" %in% names(out))
    expect_true("sample_id" %in% names(out))
    expect_equal(out$cdr3_aa, c("CASSF", "CASSG"))
})

test_that(".standardize_colnames maps AIRR column names", {
    df <- data.frame(
        junction_aa = c("CASSF", "CASSG"),
        v_call = c("TRBV5-1", "TRBV6-1"),
        clone_count = c(10, 20),
        stringsAsFactors = FALSE
    )
    out <- immNephila:::.standardize_colnames(df)
    expect_true("cdr3_aa" %in% names(out))
    expect_true("v_gene" %in% names(out))
    expect_true("count" %in% names(out))
    expect_equal(out$count, c(10, 20))
})

test_that(".standardize_colnames preserves canonical names", {
    df <- data.frame(
        cdr3_aa = c("CASSF", "CASSG"),
        v_gene = c("TRBV5-1", "TRBV6-1"),
        count = c(10, 20),
        sample_id = c("S1", "S2"),
        stringsAsFactors = FALSE
    )
    out <- immNephila:::.standardize_colnames(df)
    expect_equal(names(out), names(df))
})

test_that(".standardize_colnames preserves unmapped columns", {
    df <- data.frame(
        cdr3_aa = c("CASSF", "CASSG"),
        custom_column = c("X", "Y"),
        stringsAsFactors = FALSE
    )
    out <- immNephila:::.standardize_colnames(df)
    expect_true("custom_column" %in% names(out))
})

test_that(".standardize_colnames maps count aliases", {
    for (alt in c("counts", "clone_count", "cloneCount",
                  "frequency", "Frequency")) {
        df <- data.frame(
            cdr3_aa = "CASSF",
            x = 5,
            stringsAsFactors = FALSE
        )
        names(df)[2] <- alt
        out <- immNephila:::.standardize_colnames(df)
        expect_true("count" %in% names(out),
                    info = paste("Failed for alias:", alt))
    }
})

# --------------------------------------------------------------------------
# .needs_extraction()
# --------------------------------------------------------------------------

test_that(".needs_extraction returns FALSE for data.frame", {
    df <- data.frame(cdr3_aa = "CASSF")
    expect_false(immNephila:::.needs_extraction(df))
})

test_that(".needs_extraction returns TRUE for a plain list", {
    lst <- list(
        S1 = data.frame(CTaa = "CASSF_CASSG", CTgene = "TRBV5.TRBJ1_TRBV6.TRBJ2"),
        S2 = data.frame(CTaa = "CASSH_CASSK", CTgene = "TRBV7.TRBJ3_TRBV8.TRBJ4")
    )
    expect_true(immNephila:::.needs_extraction(lst))
})

test_that(".needs_extraction returns FALSE for data.table", {
    dt <- data.table::data.table(cdr3_aa = "CASSF")
    expect_false(immNephila:::.needs_extraction(dt))
})

# --------------------------------------------------------------------------
# .combine_grouped_ir()
# --------------------------------------------------------------------------

test_that(".combine_grouped_ir adds sample_id from list names", {
    ir_list <- list(
        patient_01 = data.frame(cdr3_aa = c("CASSF", "CASSG"),
                                 v = c("TRBV5-1", "TRBV6-1"),
                                 stringsAsFactors = FALSE),
        patient_02 = data.frame(cdr3_aa = c("CASSH"),
                                 v = c("TRBV7-1"),
                                 stringsAsFactors = FALSE)
    )
    out <- immNephila:::.combine_grouped_ir(ir_list, group.by = NULL)
    expect_true("sample_id" %in% names(out))
    expect_equal(nrow(out), 3)
    expect_equal(out$sample_id[1:2], c("patient_01", "patient_01"))
    expect_equal(out$sample_id[3], "patient_02")
})

test_that(".combine_grouped_ir preserves existing group column", {
    ir_list <- list(
        S1 = data.frame(cdr3_aa = "CASSF", sample_id = "S1",
                         stringsAsFactors = FALSE),
        S2 = data.frame(cdr3_aa = "CASSG", sample_id = "S2",
                         stringsAsFactors = FALSE)
    )
    out <- immNephila:::.combine_grouped_ir(ir_list, group.by = "sample_id")
    expect_equal(nrow(out), 2)
    expect_equal(out$sample_id, c("S1", "S2"))
})

# --------------------------------------------------------------------------
# Integration: .standardize_colnames feeds into build_network
# --------------------------------------------------------------------------

test_that("build_network accepts data with immApex-style column names", {
    df <- data.frame(
        cdr3_aa = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSPGQ"),
        v = c("TRBV5-1", "TRBV5-1", "TRBV6-1", "TRBV5-1"),
        stringsAsFactors = FALSE
    )
    # Column 'v' should be mapped to 'v_gene'
    g <- build_network(df, threshold = 0.3, filter_v = FALSE, verbose = FALSE)
    expect_true(igraph::is_igraph(g))
    expect_equal(igraph::vcount(g), 4)
})

test_that("build_network accepts data with scRepertoire-style column names", {
    df <- data.frame(
        CDR3b = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSPGQ"),
        TRBV = c("TRBV5-1", "TRBV5-1", "TRBV6-1", "TRBV5-1"),
        stringsAsFactors = FALSE
    )
    g <- build_network(df, threshold = 0.3, filter_v = FALSE, verbose = FALSE)
    expect_true(igraph::is_igraph(g))
    expect_equal(igraph::vcount(g), 4)
})

test_that("build_network accepts data with AIRR-style column names", {
    df <- data.frame(
        junction_aa = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSPGQ"),
        v_call = c("TRBV5-1", "TRBV5-1", "TRBV6-1", "TRBV5-1"),
        clone_count = c(10, 5, 3, 2),
        stringsAsFactors = FALSE
    )
    g <- build_network(df, threshold = 0.3, filter_v = FALSE,
                       count_col = "count", verbose = FALSE)
    expect_true(igraph::is_igraph(g))
    counts <- igraph::vertex_attr(g, "count")
    expect_true(all(counts > 0))
})

test_that("build_network errors on unsupported input type", {
    expect_error(build_network(42), "Unsupported input type")
})


# ---------------------------------------------------------------------------
# 0.99.4: a valid v_col is no longer rejected after standardisation
# ---------------------------------------------------------------------------

test_that(".canonical_col maps aliases but leaves present names alone", {
  df <- immNephila:::.standardize_colnames(
    data.frame(cdr3 = "CASSF", v = "TRBV20-1")
  )
  expect_equal(names(df), c("cdr3_aa", "v_gene"))
  expect_equal(immNephila:::.canonical_col("v", df), "v_gene")
  expect_equal(immNephila:::.canonical_col("cdr3", df), "cdr3_aa")
  expect_equal(immNephila:::.canonical_col("v_gene", df), "v_gene")
  expect_null(immNephila:::.canonical_col(NULL, df))

  # When the data carries both an alias and its canonical name,
  # .standardize_colnames() deliberately does not rename, so the argument
  # must be left pointing at the column the caller named.
  both <- data.frame(v = 1, v_gene = 2)
  expect_equal(immNephila:::.canonical_col("v", both), "v")
})

test_that("build_network accepts every V alias under filter_v = TRUE", {
  df <- data.frame(
    cdr3 = c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF"),
    v = "TRBV20-1",
    count = 1
  )
  ref <- build_network(df, seq_col = "cdr3", v_col = "v", filter_v = TRUE,
                       threshold = 0.2, verbose = FALSE)

  for (vc in c("v", "TRBV", "v_call", "v.gene", "Vgene", "v.segm")) {
    d <- df
    names(d)[2] <- vc
    g <- build_network(d, seq_col = "cdr3", v_col = vc, filter_v = TRUE,
                       threshold = 0.2, verbose = FALSE)
    # the alias is cosmetic: the graph must be identical
    expect_equal(igraph::vcount(g), igraph::vcount(ref), info = vc)
    expect_equal(igraph::ecount(g), igraph::ecount(ref), info = vc)
    expect_equal(sort(igraph::E(g)$weight), sort(igraph::E(ref)$weight),
                 info = vc)
  }
})

test_that("build_network accepts sequence-column aliases too", {
  df <- data.frame(
    junction_aa = c("CASSLGQAYF", "CASSLGQAYW", "CASSLGQGYF"),
    v_call = "TRBV20-1",
    count = 1
  )
  g <- build_network(df, seq_col = "junction_aa", v_col = "v_call",
                     filter_v = TRUE, threshold = 0.2, verbose = FALSE)
  expect_s3_class(g, "igraph")
  expect_equal(igraph::vcount(g), 3)
})
