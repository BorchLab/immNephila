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
