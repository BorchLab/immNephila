# immNephila

Multi-layer repertoire network analysis for adaptive immune receptor sequencing (AIRR) data

## Introduction

<img align="right" src="https://github.com/ncborcherding/immNephila/blob/main/www/immnephia_hex.png" width="305" height="352">

immNephila is an R package designed for building and analyzing multi-layer repertoire networks from immune receptor sequencing data. Unlike single-layer approaches, immNephila allows users to construct and explore networks that integrate multiple similarity metrics (e.g., nucleotide edit distance, amino acid similarity, V/J gene usage, HLA restriction, metadata layers). This approach captures the complexity of adaptive immune repertoires while enabling scalable, customizable analyses.

Applications include:

* Identifying clonal expansions and convergent motifs
* Integrating nucleotide- and amino acid–based similarities into unified graphs
* Exploring repertoire diversity through network topology
* Comparing immune repertoires across conditions (disease, transplantation, infection)
& Providing a foundation for machine learning with graph-structured data

## Key Features

* **Multi-layer networks**: Combine nucleotide, amino acid, and gene-level similarity in a unified representation.
* **Flexible distance metrics**: Choose from Hamming, Levenshtein, BLOSUM62 similarity, or user-defined metrics.
* **Efficient graph construction**: Built on top of data.table and igraph for scalable analysis of large repertoires.
* **Layer integration strategies**: Collapse, weight, or maintain distinct layers depending on analytic goals.
* **Topological summaries**: Degree distribution, clustering coefficients, betweenness, modularity, and assortativity.
* **Community detection**: Detect repertoire communities using Louvain, Leiden, or hierarchical clustering.
* **Visualization**: Built-in wrappers for ggraph and ggplot2 for publication-quality network plots.
* **Export compatibility**: Export graphs to Cytoscape or tidygraph for extended downstream analyses.

## Installation 

```
devtools::install_github("BorchLab/immNephila")
```

## Getting Started

```
# Example: Build a two-layer network with nucleotide and amino acid distances
data("example_repertoire")

net <- build_multilayer_network(
  repertoire = example_repertoire,
  layers = list(
    nt = list(type = "nucleotide", method = "levenshtein", max_distance = 2),
    aa = list(type = "amino_acid", method = "hamming", max_distance = 1)
  )
)

# Summarize network structure
summary_network(net)

# Visualize with ggraph
plot_network(net, layer = "aa", node_color = "clone_size")
```

Concepts

A multi-layer repertoire network consists of nodes (unique immune receptor sequences) connected by edges representing different types of similarity. Each layer corresponds to a similarity type (e.g., nucleotide edit distance, amino acid substitution, shared V gene usage). Layers can be:

* Independent (analyzed separately)
* Integrated (collapsed into a weighted graph)
* Annotated (edges labeled by layer for multi-modal exploration)

## Roadmap

- [] GPU-accelerated similarity computation
- [] Integration with Seurat and SingleCellExperiment objects
- [] Support for multi-omic layers (e.g., transcriptomic similarity)
- [] Extended visualization templates (force-directed embeddings, UpSet plots of layers)

## Bug Reports/New Features

#### If you run into any issues or bugs please submit a [GitHub issue](https://github.com/BorchLab/immNephila/issues) with details of the issue.

- If possible please include a [reproducible example](https://reprex.tidyverse.org/). 

#### Any requests for new features or enhancements can also be submitted as [GitHub issues](https://github.com/BorchLab/immNephila/issues).

#### [Pull Requests](https://github.com/BorchLab/immNephila/pulls) are welcome for bug fixes, new features, or enhancements.
