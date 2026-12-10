# immNephila

<!-- badges: start -->
[![R-CMD-check](https://github.com/BorchLab/immNephila/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/BorchLab/immNephila/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/BorchLab/immNephila/graph/badge.svg)](https://app.codecov.io/gh/BorchLab/immNephila)
<!-- badges: end -->

### Introduction

<img align="right" src="https://github.com/ncborcherding/immNephila/blob/main/www/immnephila_hex.png" width="305" height="352">

immNephila constructs TCR/BCR sequence-similarity networks with pluggable edge weight modes (binary, weighted), extracts topological features at multiple resolutions via PAGA-style graph abstraction, and computes repertoire-level distances via optimal transport. Designed to extend [immApex](https://github.com/BorchLab/immApex) network construction with biophysically motivated metrics and hierarchical community analysis.

### Key capabilities

- **Network construction** with binary or continuous-weighted edges, V-gene partitioning, and multiple distance metrics (normalized Levenshtein, Levenshtein, Hamming)
- **Paired-chain networks** combining alpha and beta TCR chains with per-edge chain resolution, union/intersection edge rules, and dual-alpha handling
- **Multi-resolution community detection** using Leiden/Louvain with PAGA graph abstraction for hierarchical repertoire architecture
- **Optimal transport** (Wasserstein/Earth Mover's Distance) for direct comparison of entire repertoire distributions over shared sequence-similarity graphs
- **Beta-backbone reference graphs** with alpha-chain weight modulation for cross-patient paired-chain comparisons
- **Longitudinal transport decomposition** into persistent, short-range, and long-range components for tracking immune dynamics
- **Chain-partition consistency** measuring agreement between alpha-only and beta-only community structures via adjusted Rand index
- **Similarity-sensitive diversity** (Leinster-Cobbold) that accounts for sequence similarity when measuring clonal diversity

## Installation

```r
devtools::install_github("BorchLab/immNephila")
```

## Quick Start

```r
library(immNephila)
data(nephila_example)

# Build a weighted network from one sample
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
g <- build_network(sub, weight_mode = "weighted", threshold = 0.15,
                   filter_v = FALSE)

# Summarize topology
summarize_network(g, metrics = "basic")

# Detect communities
comm <- detect_communities(g, resolution = 0.5)

# Build PAGA graph
pg <- build_paga_graph(g, comm$membership)

# Visualize
plot_network(g, color_by = "v_gene")
```

### Paired-Chain Network

```r
data(nephila_paired_example)

# Build a paired-chain network using both alpha and beta CDR3 sequences
sub_paired <- nephila_paired_example[nephila_paired_example$sample_id == "patient_01_pre", ]
g_paired <- build_network(sub_paired,
                          chain_mode = "paired",
                          edge_rule = "union",
                          threshold = c(alpha = 0.15, beta = 0.15),
                          filter_v = FALSE)

# Each edge records which chain drove the connection
table(igraph::edge_attr(g_paired, "dominant_chain"))

# Chain-partition consistency: do alpha and beta agree on community structure?
chain_partition_consistency(g_paired)
```

### Beta-Backbone Reference Graph

```r
# Cross-patient reference with beta backbone + alpha modulation
rg_paired <- build_reference_graph(nephila_paired_example,
                                   seq_col = "cdr3_aa_beta",
                                   v_col = "v_gene_beta",
                                   seq_col_alpha = "cdr3_aa_alpha",
                                   v_col_alpha = "v_gene_alpha",
                                   threshold = 0.15,
                                   threshold_alpha = 0.1,
                                   lambda = 0.2,
                                   filter_v = FALSE)
```

### Optimal Transport Pipeline

```r
# Build cohort reference graph
rg <- build_reference_graph(nephila_example, threshold = 0.15,
                            filter_v = FALSE)

# Compute transport cost matrix
dm <- compute_graph_distances(rg)

# Map samples onto reference
d1 <- map_repertoire_distribution(
  nephila_example[nephila_example$sample_id == "patient_01_pre", ], rg)
d2 <- map_repertoire_distribution(
  nephila_example[nephila_example$sample_id == "patient_01_post", ], rg)

# Debiased Sinkhorn divergence. epsilon is in cost units; NULL picks
# 5% of the median cost
w <- repertoire_wasserstein(d1, d2, dm, method = "sinkhorn", epsilon = NULL)
w$distance
unmatched_mass(d1)  # share of counts with no reference node
```

### Large repertoires (100,000+ clones)

A dense cost matrix needs `8 n^2` bytes, which is 80 GB at 100,000 nodes.
Two paths avoid it. Both plug into the same transport functions.

```r
# Fixed-length PAGA features: one flat vector, same names at every graph size
feats <- multires_paga_features(rg, features_only = TRUE, seed = 1)

# 1. Community-level transport: K x K cost between communities
comm <- detect_communities(rg, resolution = 0.05, seed = 1)
cm <- compute_graph_distances(rg, coarse = TRUE, membership = comm$membership)
c1 <- map_repertoire_distribution(
  nephila_example[nephila_example$sample_id == "patient_01_pre", ], rg,
  membership = comm$membership)

# 2. Node-level transport on a truncated cost min(d, max_dist). Only pairs
#    closer than max_dist are stored; the rest share one cost.
tc <- compute_graph_distances(rg, max_dist = 3, sparse = TRUE, n_threads = 4)
w_node <- repertoire_wasserstein(d1, d2, tc, epsilon = NULL)
```

## Bug Reports / Feature Requests

If you run into any issues, please submit a [GitHub issue](https://github.com/BorchLab/immNephila/issues) with a [reproducible example](https://reprex.tidyverse.org/).

[Pull requests](https://github.com/BorchLab/immNephila/pulls) are welcome.
