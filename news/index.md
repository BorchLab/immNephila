# Changelog

## immNephila 0.99.0

### Features

- [`build_network()`](../reference/build_network.md) constructs TCR
  sequence-similarity networks with binary or weighted edges and V-gene
  partitioning.
- [`build_edge_list()`](../reference/build_edge_list.md) provides
  low-level edge list computation using immApex’s C++ distance backend.
- [`summarize_network()`](../reference/summarize_network.md) computes
  comprehensive topological summary statistics (degree, clustering,
  centrality, community metrics).
- [`compare_networks()`](../reference/compare_networks.md) compares
  topological features between networks.
- [`detect_communities()`](../reference/detect_communities.md) wraps
  Leiden/Louvain/walktrap community detection.
- [`paga_connectivity()`](../reference/paga_connectivity.md) and
  [`build_paga_graph()`](../reference/build_paga_graph.md) implement
  PAGA-style graph abstraction for hierarchical network representation.
- [`multires_paga_features()`](../reference/multires_paga_features.md)
  extracts topological features at multiple resolution levels.
- [`class_diversity()`](../reference/class_diversity.md) computes
  Leinster-Cobbold similarity-sensitive diversity (generalized Hill
  numbers).
- [`build_reference_graph()`](../reference/build_reference_graph.md)
  constructs cohort-level reference graphs for optimal transport
  analysis.
- [`repertoire_wasserstein()`](../reference/repertoire_wasserstein.md)
  computes Wasserstein distances between repertoire distributions using
  Sinkhorn approximation or exact methods.
- [`longitudinal_transport()`](../reference/longitudinal_transport.md)
  decomposes transport plans into persistent, short-range, and
  long-range components.
- Visualization functions:
  [`plot_network()`](../reference/plot_network.md),
  [`plot_degree_distribution()`](../reference/plot_degree_distribution.md),
  [`plot_edge_weight_distribution()`](../reference/plot_edge_weight_distribution.md),
  [`plot_paga_graph()`](../reference/plot_paga_graph.md),
  [`plot_transport()`](../reference/plot_transport.md).
- I/O functions: [`export_graphml()`](../reference/export_graphml.md),
  [`export_edge_list()`](../reference/export_edge_list.md),
  [`read_network()`](../reference/read_network.md).
- Utility functions:
  [`filter_network()`](../reference/filter_network.md),
  [`merge_networks()`](../reference/merge_networks.md).
