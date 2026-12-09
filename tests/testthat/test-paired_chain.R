# test-paired_chain.R
# Tests for paired-chain (alpha + beta) network functionality

# ---------- helpers -----------------------------------------------------------
make_paired_df <- function() {
  data.frame(
    cdr3_aa_alpha = c("CAVDAGN", "CAVDAGR", "CAGSTYQ", "CAVDAGN",
                       "CAXXYYQ", "CAVDAGN", "CAGSTYQ", "CAVDAGR"),
    v_gene_alpha  = c("TRAV1-2", "TRAV1-2", "TRAV12-1", "TRAV1-2",
                       "TRAV3-1", "TRAV1-2", "TRAV12-1", "TRAV1-2"),
    cdr3_aa_beta  = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSLGQ",
                       "CAXXYYY", "CASSLGR", "CASSFGQ", "CASSLGQ"),
    v_gene_beta   = c("TRBV5-1", "TRBV5-1", "TRBV5-1", "TRBV5-1",
                       "TRBV7-2", "TRBV5-1", "TRBV5-1", "TRBV5-1"),
    count         = c(10L, 5L, 3L, 7L, 1L, 2L, 4L, 6L),
    sample_id     = rep("s1", 8),
    stringsAsFactors = FALSE
  )
}

make_paired_cohort <- function() {
  df1 <- make_paired_df()
  df1$sample_id <- "patient_01"
  df2 <- make_paired_df()
  df2$sample_id <- "patient_02"
  # Shift some beta sequences in patient 2

  df2$cdr3_aa_beta[5] <- "CASSYYY"
  rbind(df1, df2)
}

make_dual_alpha_df <- function() {
  data.frame(
    cdr3_aa_alpha = c("CAVDAGN;CAGSTYQ", "CAVDAGR", "CAGSTYQ",
                       "CAVDAGN;CAXXYYQ"),
    v_gene_alpha  = c("TRAV1-2;TRAV12-1", "TRAV1-2", "TRAV12-1",
                       "TRAV1-2;TRAV3-1"),
    cdr3_aa_beta  = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CASSLGQ"),
    v_gene_beta   = c("TRBV5-1", "TRBV5-1", "TRBV5-1", "TRBV5-1"),
    count         = c(10L, 5L, 3L, 1L),
    sample_id     = rep("s1", 4),
    stringsAsFactors = FALSE
  )
}


# ===== build_network() with chain_mode = "paired" ===========================

test_that("paired-chain build_network returns igraph with correct attributes", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = c(alpha = 0.2, beta = 0.2),
                     weight_mode = "weighted",
                     verbose = FALSE)

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::graph_attr(g, "chain_mode"), "paired")
  expect_equal(igraph::graph_attr(g, "edge_rule"), "union")

  # Vertex attributes should have both chains
  expect_true("cdr3_aa_alpha" %in% igraph::vertex_attr_names(g))
  expect_true("cdr3_aa_beta" %in% igraph::vertex_attr_names(g))
  expect_true("v_gene_alpha" %in% igraph::vertex_attr_names(g))
  expect_true("v_gene_beta" %in% igraph::vertex_attr_names(g))

  # Edge attributes for paired mode
  if (igraph::ecount(g) > 0) {
    expect_true("dominant_chain" %in% igraph::edge_attr_names(g))
    expect_true("distance_alpha" %in% igraph::edge_attr_names(g))
    expect_true("distance_beta" %in% igraph::edge_attr_names(g))
    dom <- igraph::E(g)$dominant_chain
    expect_true(all(dom %in% c("alpha", "beta")))
  }
})

test_that("paired-chain deduplication works correctly", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = c(alpha = 0.2, beta = 0.2),
                     filter_v = TRUE,
                     verbose = FALSE)

  # Deduplicated: unique combos of (alpha, v_alpha, beta, v_beta)
  n_nodes <- igraph::vcount(g)
  # The data has some duplicates across the 8 rows

  expect_lt(n_nodes, nrow(df))
  expect_gt(n_nodes, 0)
})

test_that("paired mode with scalar threshold recycles to both chains", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = 0.15,
                     verbose = FALSE)

  expect_equal(igraph::graph_attr(g, "threshold_alpha"), 0.15)
  expect_equal(igraph::graph_attr(g, "threshold_beta"), 0.15)
})

test_that("paired mode stores thresholds correctly", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = c(alpha = 0.1, beta = 0.2),
                     verbose = FALSE)

  expect_equal(igraph::graph_attr(g, "threshold_alpha"), 0.1)
  expect_equal(igraph::graph_attr(g, "threshold_beta"), 0.2)
})

test_that("edge_rule = 'intersection' produces fewer edges than 'union'", {
  df <- make_paired_df()
  g_union <- build_network(df,
                           seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                           v_col = c("v_gene_alpha", "v_gene_beta"),
                           chain_mode = "paired",
                           edge_rule = "union",
                           threshold = c(alpha = 0.3, beta = 0.3),
                           filter_v = FALSE,
                           verbose = FALSE)
  g_inter <- build_network(df,
                           seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                           v_col = c("v_gene_alpha", "v_gene_beta"),
                           chain_mode = "paired",
                           edge_rule = "intersection",
                           threshold = c(alpha = 0.3, beta = 0.3),
                           filter_v = FALSE,
                           verbose = FALSE)

  expect_lte(igraph::ecount(g_inter), igraph::ecount(g_union))
})

test_that("binary weight_mode in paired mode sets all weights to 1", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = c(alpha = 0.3, beta = 0.3),
                     weight_mode = "binary",
                     filter_v = FALSE,
                     verbose = FALSE)

  if (igraph::ecount(g) > 0) {
    expect_true(all(igraph::E(g)$weight == 1))
  }
})


# ===== Single-chain backward compatibility ====================================

test_that("single-chain mode is unchanged with new parameters present", {
  df <- data.frame(
    cdr3_aa = c("CASSLGQ", "CASSLGR", "CASSFGQ", "CAXXYYY", "CASSLGQ"),
    v_gene  = c("TRBV5-1", "TRBV5-1", "TRBV5-1", "TRBV7-2", "TRBV5-1"),
    count   = c(10L, 5L, 3L, 1L, 7L),
    stringsAsFactors = FALSE
  )

  g1 <- build_network(df, threshold = 0.15, verbose = FALSE)
  g2 <- build_network(df, threshold = 0.15, chain_mode = "single",
                      verbose = FALSE)

  # Same structure
  expect_equal(igraph::vcount(g1), igraph::vcount(g2))
  expect_equal(igraph::ecount(g1), igraph::ecount(g2))

  # chain_mode attribute
  expect_equal(igraph::graph_attr(g2, "chain_mode"), "single")
})


# ===== Dual-alpha handling ====================================================

test_that("dual-alpha with min_distance mode works", {
  df <- make_dual_alpha_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     dual_alpha = "min_distance",
                     threshold = c(alpha = 0.3, beta = 0.3),
                     filter_v = FALSE,
                     verbose = FALSE)

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::graph_attr(g, "dual_alpha"), "min_distance")
  expect_gt(igraph::vcount(g), 0)
})

test_that("dual-alpha with dominant mode works", {
  df <- make_dual_alpha_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     dual_alpha = "dominant",
                     threshold = c(alpha = 0.3, beta = 0.3),
                     filter_v = FALSE,
                     verbose = FALSE)

  expect_true(igraph::is_igraph(g))
  expect_equal(igraph::graph_attr(g, "dual_alpha"), "dominant")
})


# ===== build_reference_graph() with alpha modulation ==========================

test_that("build_reference_graph with alpha modulation runs", {
  cohort <- make_paired_cohort()
  rg <- build_reference_graph(
    cohort,
    seq_col = "cdr3_aa_beta",
    v_col = "v_gene_beta",
    seq_col_alpha = "cdr3_aa_alpha",
    v_col_alpha = "v_gene_alpha",
    threshold = 0.3,
    threshold_alpha = 0.3,
    lambda = 0.2,
    weight_mode = "weighted",
    filter_v = FALSE,
    verbose = FALSE
  )

  expect_true(igraph::is_igraph(rg))
  expect_true(isTRUE(igraph::graph_attr(rg, "paired_reference")))
  expect_equal(igraph::graph_attr(rg, "lambda"), 0.2)

  # Alpha vertex attribute should exist
  expect_true("cdr3_aa_alpha" %in% igraph::vertex_attr_names(rg))
})

test_that("alpha modulation is aligned to vertices, not to sample_map rows", {
  # make_paired_cohort() has 7 unique (beta, alpha) pairs over 5 unique beta
  # CDR3s, so sample_map is longer than the vertex set. Vertices 4 and 5
  # (beta CAXXYYY and CASSYYY) both carry alpha CAXXYYQ, so their alpha
  # distance is exactly 0 and that edge must take the full lambda boost.
  # Passing sample_map's own alpha column instead read its row 5 (CAVDAGN),
  # found no alpha edge, and substituted threshold_alpha, which silently
  # dropped the modulation on the one edge that deserved it most. The old
  # code returned sim_alpha 0 and weight 0.7142857 for that edge.
  cohort <- make_paired_cohort()
  rg <- build_reference_graph(
    cohort,
    seq_col = "cdr3_aa_beta",
    v_col = "v_gene_beta",
    seq_col_alpha = "cdr3_aa_alpha",
    v_col_alpha = "v_gene_alpha",
    threshold = 0.3,
    threshold_alpha = 0.3,
    lambda = 0.2,
    weight_mode = "weighted",
    filter_v = FALSE,
    verbose = FALSE
  )

  expect_equal(length(igraph::V(rg)$cdr3_aa_alpha), igraph::vcount(rg))

  el <- igraph::as_data_frame(rg, what = "edges")
  alpha_v <- igraph::V(rg)$cdr3_aa_alpha
  from_i <- match(as.character(el$from), igraph::V(rg)$name)
  to_i <- match(as.character(el$to), igraph::V(rg)$name)
  same_alpha <- alpha_v[from_i] == alpha_v[to_i]

  expect_true(any(same_alpha))

  # Identical alpha chains sit at distance 0, so
  # sim_alpha = max(0, 1 - d / threshold_alpha) = 1.
  expect_equal(el$distance_alpha[same_alpha], rep(0, sum(same_alpha)))
  expect_equal(el$sim_alpha[same_alpha], rep(1, sum(same_alpha)))

  # weight = sim_beta * (1 + lambda * sim_alpha), with sim_beta = 1 - distance
  expect_equal(el$weight[same_alpha], (1 - el$distance[same_alpha]) * 1.2)

  # An edge with no alpha neighbour keeps its beta weight untouched.
  no_alpha <- el$sim_alpha == 0
  expect_true(any(no_alpha))
  expect_equal(el$weight[no_alpha], 1 - el$distance[no_alpha])
})

test_that(".modulate_weights_alpha rejects a misaligned alpha vector", {
  g <- igraph::make_empty_graph(n = 3, directed = FALSE)
  g <- igraph::add_edges(g, c(1, 2))
  igraph::V(g)$name <- as.character(seq_len(3))
  igraph::E(g)$weight <- 1

  expect_error(
    .modulate_weights_alpha(
      g = g,
      alpha_seqs = c("CAVDAGN", "CAVDAGR", "CAGSTYQ", "CAXXYYQ"),
      threshold_alpha = 0.3,
      lambda = 0.2,
      filter_v = FALSE
    ),
    "one alpha sequence per vertex"
  )

  expect_error(
    .modulate_weights_alpha(
      g = g,
      alpha_seqs = c("CAVDAGN", "CAVDAGR", "CAGSTYQ"),
      v_genes_alpha = c("TRAV1-2", "TRAV1-2"),
      threshold_alpha = 0.3,
      lambda = 0.2,
      filter_v = TRUE
    ),
    "v_genes_alpha has length"
  )
})

test_that("build_reference_graph with lambda=0 is pure beta-backbone", {
  cohort <- make_paired_cohort()
  rg_pure <- build_reference_graph(
    cohort,
    seq_col = "cdr3_aa_beta",
    v_col = "v_gene_beta",
    seq_col_alpha = "cdr3_aa_alpha",
    threshold = 0.3,
    lambda = 0,
    filter_v = FALSE,
    verbose = FALSE
  )

  rg_single <- build_reference_graph(
    cohort,
    seq_col = "cdr3_aa_beta",
    v_col = "v_gene_beta",
    threshold = 0.3,
    filter_v = FALSE,
    verbose = FALSE
  )

  # Same topology (same number of edges)
  expect_equal(igraph::ecount(rg_pure), igraph::ecount(rg_single))
})

test_that("build_reference_graph without alpha is unchanged", {
  cohort <- make_paired_cohort()
  rg <- build_reference_graph(
    cohort,
    seq_col = "cdr3_aa_beta",
    v_col = "v_gene_beta",
    threshold = 0.3,
    filter_v = FALSE,
    verbose = FALSE
  )

  expect_true(igraph::is_igraph(rg))
  expect_true("samples" %in% igraph::vertex_attr_names(rg))
  # No paired_reference attribute
  expect_null(igraph::graph_attr(rg, "paired_reference"))
})


# ===== Column standardization =================================================

test_that("alpha column names are standardized", {
  df <- data.frame(
    CDR3a = c("CAVDAGN", "CAVDAGR"),
    TRAV  = c("TRAV1-2", "TRAV1-2"),
    cdr3_aa_beta = c("CASSLGQ", "CASSLGR"),
    v_gene_beta  = c("TRBV5-1", "TRBV5-1"),
    stringsAsFactors = FALSE
  )
  std <- immNephila:::.standardize_colnames(df)
  expect_true("cdr3_aa_alpha" %in% names(std))
  expect_true("v_gene_alpha" %in% names(std))
})


# ===== validate_input with paired columns ====================================

test_that("validate_input accepts vector seq_col", {
  df <- make_paired_df()
  dt <- validate_input(df,
                       seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                       v_col = c("v_gene_alpha", "v_gene_beta"),
                       filter_v = TRUE)
  expect_true(data.table::is.data.table(dt))
  expect_gt(nrow(dt), 0)
})

test_that("validate_input rejects missing paired columns", {
  df <- data.frame(cdr3_aa_beta = "CASSLGQ", v_gene_beta = "TRBV5-1",
                   stringsAsFactors = FALSE)
  expect_error(
    validate_input(df,
                   seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                   v_col = c("v_gene_alpha", "v_gene_beta"),
                   filter_v = TRUE),
    "not found"
  )
})

test_that("validate_input allows semicolons in alpha column only", {
  df <- data.frame(
    cdr3_aa_alpha = c("CAVDAGN;CAGSTYQ", "CAVDAGR"),
    cdr3_aa_beta  = c("CASSLGQ", "CASSLGR"),
    v_gene_alpha  = c("TRAV1-2", "TRAV1-2"),
    v_gene_beta   = c("TRBV5-1", "TRBV5-1"),
    stringsAsFactors = FALSE
  )
  dt <- validate_input(df,
                       seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                       v_col = c("v_gene_alpha", "v_gene_beta"),
                       filter_v = TRUE)
  expect_equal(nrow(dt), 2)
})


# ===== PAGA paired-chain features =============================================

test_that("multires_paga_features includes chain features for paired graphs", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = c(alpha = 0.3, beta = 0.3),
                     filter_v = FALSE,
                     verbose = FALSE)

  # Only run if we have edges (community detection needs them)
  skip_if(igraph::ecount(g) == 0, "No edges in paired graph")

  mr <- multires_paga_features(g, resolutions = c(0.5))
  feats <- mr$resolution_0.5$features

  expect_true("alpha_fraction" %in% names(feats))
  expect_true("chain_dominance_entropy" %in% names(feats))
  expect_true("cross_chain_communities" %in% names(feats))

  # alpha_fraction should be between 0 and 1
  expect_gte(feats[["alpha_fraction"]], 0)
  expect_lte(feats[["alpha_fraction"]], 1)
})

test_that("multires_paga_features omits chain features for single-chain", {
  df <- data.frame(
    cdr3_aa = c("CASSLGQ", "CASSLGR", "CASSFGQ"),
    v_gene  = c("TRBV5-1", "TRBV5-1", "TRBV5-1"),
    stringsAsFactors = FALSE
  )
  g <- build_network(df, threshold = 0.3, filter_v = FALSE, verbose = FALSE)

  skip_if(igraph::ecount(g) == 0, "No edges")

  # A 3-node graph collapses to one community here; only the names matter
  mr <- suppressWarnings(multires_paga_features(g, resolutions = c(0.5)))
  feats <- mr$resolution_0.5$features

  # Should NOT have paired-chain features
  expect_false("alpha_fraction" %in% names(feats))
})


# ===== chain_partition_consistency ============================================

test_that("chain_partition_consistency returns ARI for paired graph", {
  df <- make_paired_df()
  g <- build_network(df,
                     seq_col = c("cdr3_aa_alpha", "cdr3_aa_beta"),
                     v_col = c("v_gene_alpha", "v_gene_beta"),
                     chain_mode = "paired",
                     threshold = c(alpha = 0.3, beta = 0.3),
                     filter_v = FALSE,
                     verbose = FALSE)

  skip_if(igraph::ecount(g) == 0, "No edges in paired graph")

  # May return NA if all edges are one chain type
  ari <- chain_partition_consistency(g, resolution = 0.5)
  expect_true(is.numeric(ari))
  expect_true(length(ari) == 1)
})

test_that("chain_partition_consistency errors for single-chain graph", {
  df <- data.frame(
    cdr3_aa = c("CASSLGQ", "CASSLGR", "CASSFGQ"),
    v_gene  = c("TRBV5-1", "TRBV5-1", "TRBV5-1"),
    stringsAsFactors = FALSE
  )
  g <- build_network(df, threshold = 0.3, filter_v = FALSE, verbose = FALSE)

  expect_error(chain_partition_consistency(g), "dominant_chain")
})
