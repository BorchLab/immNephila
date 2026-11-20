# immNephila 0.99.1

## Scaling to 100,000+ clones

* `paga_connectivity()`, `build_paga_graph()` and `multires_paga_features()`
  aggregate edges to community pairs with one sparse accumulate. Time and
  memory are O(m + K), down from an interpreted loop over edges plus three
  dense K x K matrices. `paga_connectivity()` gains `sparse = TRUE`.
* `hierarchical_consistency()` (ARI, NMI, VI) works from the non-empty cells
  of the contingency table: O(n) per pair of partitions.
* `compute_graph_distances(coarse = TRUE)` is now implemented. It returns a
  K x K cost between communities (it was validated and ignored before).
* `compute_graph_distances(sparse = TRUE, max_dist = r)` returns a truncated
  node-level cost `min(d, r)` that stores only pairs closer than `r`. The
  pairs come from a new compiled bounded-Dijkstra kernel (Rcpp, OpenMP when
  available, forked workers otherwise).
* The Sinkhorn solver runs on that truncated cost without densifying it: the
  kernel is a sparse matrix plus a constant, so a product costs
  O(nnz + n). `repertoire_wasserstein()`, `cohort_ot_matrix()`,
  `longitudinal_transport()`, `transport_features()` and
  `depth_sensitivity()` accept either cost type.
* `cohort_ot_matrix()` solves pairs in batches (`batch_size`), one
  matrix-matrix product per iteration for the whole batch.
* `class_diversity()` keeps a graph similarity sparse (one sparse
  matrix-vector product).
* `summarize_network()`, `compare_networks()` and `public_hubs()` gain
  `centrality_cutoff`. Above 10,000 nodes betweenness and closeness use paths
  of at most 2 hops, with a message, and the cutoff is returned.
* Functions that would allocate a dense n x n matrix stop first with the
  estimated size and the alternative. `options(immNephila.max_dense_gb = 4)`
  sets the limit.
* New benchmark script `data-raw/benchmark_scaling.R`.

## Breaking changes

* `debias = TRUE` is the default in `repertoire_wasserstein()`,
  `cohort_ot_matrix()` and `longitudinal_transport()`.
* The Sinkhorn divergence is computed from the entropic objective
  `<a, f> + <b, g>`, for which `S(a, a) = 0` and `S >= 0` hold. It was
  computed from the transport cost `<P, C>` and clamped at 0. Debiased values
  change. `<P, C>` is returned as `transport_cost`.
* An `epsilon` small enough to underflow `exp(-cost / epsilon)` is an error.
  It used to cap the cost silently. The default is now `epsilon = NULL`,
  which picks 5% of the median cost and returns the value used (it was
  0.01). Sinkhorn stops on marginal error (`tol`), reports `converged`, and
  warns when it hits `max_iter` (default raised to 5000).
* `multires_paga_features()` default resolutions are `c(0.05, 0.5)`. The old
  top level 5.0 gives one community per node under CPM for any graph with
  similarity weights in (0, 1]. Degenerate levels (K = 1 or K = n) now return
  `NA` features with a warning.
* `compute_graph_distances()` returns a dense base matrix by default
  (`sparse = FALSE`). `sparse = TRUE` used to wrap a fully dense matrix in a
  `Matrix`; it now returns the truncated cost and needs a finite `max_dist`.
  Non-positive edge weights are an error.
* `compute_graph_distances(method = "diffusion")` is an error. It returned
  shortest paths under that name.
* `compare_networks(test = "permutation")` and `n_perm` are errors. They were
  accepted and ignored.
* `class_diversity(similarity = <igraph>)` uses `Z = I + A` with edge weights
  as similarities. The old `exp(-w / threshold)` treated similarity weights
  as distances and gave unconnected clonotypes similarity 1. `threshold` is
  deprecated. `q = 0` uses the general formula `sum(p / Zp)`.
* Betweenness and closeness count hops. Edge weights are similarities and
  were being read as path lengths.
* The Erdos-Renyi expectation in `paga_connectivity()` uses total weight per
  possible pair on weighted graphs, so observed and expected share units.
  The configuration model uses vertex strength.

## New features

* `multires_paga_features(features_only = TRUE)` returns a flat named vector
  of fixed length: 12 features per resolution (15 for paired graphs) plus ARI
  and NMI per pair of resolutions. `seed` makes the partitions reproducible.
* `map_repertoire_distribution()` returns `frac_unmatched`, `mass_unmatched`
  and `n_matched` as attributes. `unmatched_mass()` reads them.
* `detect_communities()` and `chain_partition_consistency()` gain `seed`.

## Bug fixes

* `repertoire_wasserstein(method = "exact")` used two uniform point patterns
  and ignored the input distributions.
* Removed a discarded `paga_connectivity()` call in
  `multires_paga_features()` and an unused per-community pass in
  `build_paga_graph()`. `node_sizes` was never used and is deprecated.
* The stringdist fallback in `build_edge_list()` refuses blocks above 5,000
  sequences instead of starting an all-pairs computation.

# immNephila 0.99.0

## Features

* `build_network()` constructs TCR sequence-similarity networks with binary
  or weighted edges and V-gene partitioning.
* `build_edge_list()` provides low-level edge list computation using
  immApex's C++ distance backend.
* `summarize_network()` computes comprehensive topological summary
  statistics (degree, clustering, centrality, community metrics).
* `compare_networks()` compares topological features between networks.
* `detect_communities()` wraps Leiden/Louvain/walktrap community detection.
* `paga_connectivity()` and `build_paga_graph()` implement PAGA-style
  graph abstraction for hierarchical network representation.
* `multires_paga_features()` extracts topological features at multiple
  resolution levels.
* `class_diversity()` computes Leinster-Cobbold similarity-sensitive
  diversity (generalized Hill numbers).
* `build_reference_graph()` constructs cohort-level reference graphs for
  optimal transport analysis.
* `repertoire_wasserstein()` computes Wasserstein distances between
  repertoire distributions using Sinkhorn approximation or exact methods.
* `longitudinal_transport()` decomposes transport plans into persistent,
  short-range, and long-range components.
* Visualization functions: `plot_network()`, `plot_degree_distribution()`,
  `plot_edge_weight_distribution()`, `plot_paga_graph()`, `plot_transport()`.
* I/O functions: `export_graphml()`, `export_edge_list()`, `read_network()`.
* Utility functions: `filter_network()`, `merge_networks()`.

## Depth / batch-effect robustness

* `repertoire_wasserstein()`, `cohort_ot_matrix()`, and
  `longitudinal_transport()` gain a `debias` argument that returns the
  entropic **Sinkhorn divergence**
  `S = OT_eps(a,b) - 0.5 OT_eps(a,a) - 0.5 OT_eps(b,b)` instead of the raw
  regularized cost. This removes the entropic bias (raw Sinkhorn gives
  `OT_eps(a,a) != 0`, with the bias growing with marginal entropy and thus
  correlating with repertoire depth). `cohort_ot_matrix()` computes each
  sample's self-term once, so debiasing costs `n` extra solves, not `n^2`.
* `rarefy_counts()` subsamples an integer count vector to a common depth via a
  multivariate hypergeometric draw, the standard control for sequencing-depth
  batch effects.
* `map_repertoire_distribution()` gains `rarefy_to` / `rarefy_reps` / `seed`
  to rarefy mapped clonotype counts to a common depth (averaged over draws)
  before building the distribution, and `hill_q` to reweight abundances via
  `p_i^q` (q=1 frequencies, q>1 suppresses the depth-inflated singleton tail,
  q=0 presence/absence).
* `depth_sensitivity()` rarefies a repertoire across a depth ladder and
  measures the OT distance back to its full-depth distribution, returning a
  tidy data.frame (with a fitted `slope`) that quantifies how much of a
  distance is a depth artefact rather than biology.
* `plot_depth_sensitivity()` plots the `depth_sensitivity()` rarefaction
  curve (per-draw points plus the per-depth mean), with the fitted slope as a
  subtitle.

## Performance

* `cohort_ot_matrix()` builds the Sinkhorn kernel `exp(-C / epsilon)` once and
  reuses it across all sample pairs instead of rebuilding it per pair (~2.5x
  faster on the bundled example cohort). Distribution lengths are validated
  once against the cost matrix up front.
* The Sinkhorn solver skips materializing the full transport plan when only the
  scalar distance is requested, recovering it directly as `u' (K * C) v`, and
  builds the plan as an outer-scaled Hadamard product rather than three dense
  matrix products when a plan is returned.
* `longitudinal_transport()` decomposes the transport plan over its nonzero
  off-diagonal entries instead of scanning the full dense matrix.
* `community_epitope()` matches sequences to the reference database with a keyed
  `data.table` join and computes reference-wide counts once instead of per
  community.
* Dual-alpha clonotype expansion in the network builder is vectorized, removing
  per-element vector growth.

All changes preserve numerical results to floating-point tolerance.
