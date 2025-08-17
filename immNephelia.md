---
title: "Introduction to immNephelia"
output: rmarkdown::html_vignette
vignette: >
  %\VignetteIndexEntry{Introduction to immNephelia}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---




```r
library(immNephelia)
#> Error in library(immNephelia): there is no package called 'immNephelia'
library(igraph)
#>
#> Attaching package: 'igraph'
#> The following objects are masked from 'package:stats':
#>
#>     decompose, spectrum
#> The following object is masked from 'package:base':
#>
#>     union
```

# Introduction

`immNephelia` is an R package designed to build, analyze, and visualize multilayer networks of T-cell receptor (TCR) interactions. This vignette provides an overview of the package's functionality and demonstrates how to use its core functions.

# Installation

You can install the development version of `immNephelia` from GitHub with:

```r
# install.packages("remotes")
# remotes::install_github("BorchLab/immNephelia")
```

# Network Construction

The core of the package is the `build_multilayer_network()` function. It takes a data frame of TCR, HLA, and peptide data as input and constructs a network based on specified layers and weighting schemes.

Let's use the example data included in the package.

```r
data("immNephelia_example")
#> Warning in data("immNephelia_example"): data set 'immNephelia_example' not
#> found
head(immNephelia_example)
#> Error: object 'immNephelia_example' not found
```

We can build a multilayer network including TCR-TCR interactions (based on edit distance) and TCR-HLA interactions.


```r
multilayer_net <- build_multilayer_network(
  x = immNephelia_example,
  tcr_col = "TCR_beta",
  hla_col = "HLA",
  layers = c("tcr_tcr", "tcr_hla"),
  weights = "edit",
  thresholds = list(edit = 4)
)
#> Error in build_multilayer_network(x = immNephelia_example, tcr_col = "TCR_beta", : could not find function "build_multilayer_network"
print(multilayer_net)
#> Error: object 'multilayer_net' not found
```

# Network Analysis

Once the network is built, we can analyze its properties.

## `summarize_network()`

This function provides a summary of the network's properties.


```r
summary_stats <- summarize_network(multilayer_net)
#> Error in summarize_network(multilayer_net): could not find function "summarize_network"
print(summary_stats)
#> Error: object 'summary_stats' not found
```

## `community_epitope()`

This function identifies communities within the network, which can help in identifying epitope-specific TCR clusters.


```r
net_with_communities <- community_epitope(multilayer_net)
#> Error in community_epitope(multilayer_net): could not find function "community_epitope"
print(V(net_with_communities)$community)
#> Error: object 'net_with_communities' not found
```

## `public_hubs()`

This function helps in finding highly connected "public" TCRs in the network.


```r
hubs <- public_hubs(multilayer_net, min_degree = 2)
#> Error in public_hubs(multilayer_net, min_degree = 2): could not find function "public_hubs"
print(hubs)
#> Error: object 'hubs' not found
```

# Network Visualization and Export

## `plot_network()`

This function allows for the visualization of different layers of the network. Let's plot the `tcr_tcr` layer.


```r
plot_network(multilayer_net, layer = "tcr_tcr")
#> Error in plot_network(multilayer_net, layer = "tcr_tcr"): could not find function "plot_network"
```

And now the `tcr_hla` layer.

```r
plot_network(multilayer_net, layer = "tcr_hla")
#> Error in plot_network(multilayer_net, layer = "tcr_hla"): could not find function "plot_network"
```

## `export_graphml()`

This function exports the network to a GraphML file for use in external software like Cytoscape or Gephi.


```r
# Create a temporary file for the example
tmp_file <- tempfile(fileext = ".graphml")
export_graphml(multilayer_net, path = tmp_file)
#> Error in export_graphml(multilayer_net, path = tmp_file): could not find function "export_graphml"
# Check if the file was created
file.exists(tmp_file)
#> [1] FALSE
```
