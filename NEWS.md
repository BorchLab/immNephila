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
