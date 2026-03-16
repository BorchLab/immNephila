# Introduction to immNephila

## Overview

immNephila constructs TCR/BCR sequence-similarity networks with
pluggable edge weight modes, extracts topological features at multiple
resolutions via PAGA-style graph abstraction, and computes
repertoire-level distances via optimal transport.

## Quick Start

``` r
library(immNephila)
set.seed(42)
data(nephila_example)
head(nephila_example)
#>             cdr3_aa  v_gene count      sample_id timepoint  group
#> 1 CASAPQFKSMLLAWTQF TRBV5-1     3 patient_01_pre       pre stable
#> 2 CASAPQFCSMLLAWTQF TRBV5-1     1 patient_01_pre       pre stable
#> 3 CASAQQFKSMLLAWTQF TRBV5-1     1 patient_01_pre       pre stable
#> 4 CASRGRMFSTTVCGGGF   TRBV9    10 patient_01_pre       pre stable
#> 5 CASRGRGFSTYVCGGGF   TRBV9     1 patient_01_pre       pre stable
#> 6 CASQGRMFSTTVCAGGF   TRBV9     1 patient_01_pre       pre stable
table(nephila_example$sample_id)
#> 
#> patient_01_post  patient_01_pre patient_02_post  patient_02_pre patient_03_post 
#>              90              94              84              73              95 
#>  patient_03_pre patient_04_post  patient_04_pre patient_05_post  patient_05_pre 
#>              97              74              89              78              80
```

### Build a Binary Network

``` r
sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]

g_binary <- build_network(sub, 
                          weight_mode = "binary", 
                          threshold = 0.15,
                          filter_v = FALSE)
#> Building network: 94 unique sequences (94 input rows)
#> Network: 94 nodes, 4371 edges
g_binary
#> IGRAPH 409cfbe UNW- 94 4371 -- 
#> + attr: weight_mode (g/c), threshold (g/n), method (g/c),
#> | n_input_sequences (g/n), filter_v (g/l), build_date (g/c),
#> | immNephila_version (g/c), name (v/c), cdr3_aa (v/c), count (v/n),
#> | seq_length (v/n), distance (e/n), weight (e/n)
#> + edges from 409cfbe (vertex names):
#>  [1] 65--66 65--67 65--68 65--69 65--70 65--71 65--72 65--73 65--74 65--75
#> [11] 65--76 65--77 65--78 65--79 65--80 65--81 65--82 65--83 65--84 65--85
#> [21] 65--86 65--87 65--88 65--89 65--90 65--91 65--92 65--93 65--94 66--67
#> [31] 66--68 66--69 66--70 66--71 66--72 66--73 66--74 66--75 66--76 66--77
#> [41] 66--78 66--79 66--80 66--81 66--82 66--83 66--84 66--85 66--86 66--87
#> + ... omitted several edges
```

### Build a Weighted Network

``` r
g_weighted <- build_network(sub, 
                            weight_mode = "weighted", 
                            threshold = 0.15,
                            filter_v = FALSE)
#> Building network: 94 unique sequences (94 input rows)
#> Network: 94 nodes, 4371 edges
g_weighted
#> IGRAPH e38ee00 UNW- 94 4371 -- 
#> + attr: weight_mode (g/c), threshold (g/n), method (g/c),
#> | n_input_sequences (g/n), filter_v (g/l), build_date (g/c),
#> | immNephila_version (g/c), name (v/c), cdr3_aa (v/c), count (v/n),
#> | seq_length (v/n), distance (e/n), weight (e/n)
#> + edges from e38ee00 (vertex names):
#>  [1] 65--66 65--67 65--68 65--69 65--70 65--71 65--72 65--73 65--74 65--75
#> [11] 65--76 65--77 65--78 65--79 65--80 65--81 65--82 65--83 65--84 65--85
#> [21] 65--86 65--87 65--88 65--89 65--90 65--91 65--92 65--93 65--94 66--67
#> [31] 66--68 66--69 66--70 66--71 66--72 66--73 66--74 66--75 66--76 66--77
#> [41] 66--78 66--79 66--80 66--81 66--82 66--83 66--84 66--85 66--86 66--87
#> + ... omitted several edges
```

## Network Construction in Detail

[`build_network()`](../reference/build_network.md) accepts a data.frame
with CDR3 amino acid sequences and optional V gene annotations. Key
parameters:

- **`weight_mode`**: `"binary"` (edge present/absent) or `"weighted"`
  (edge weight = 1 - normalized distance)
- **`threshold`**: Maximum distance for edge inclusion (0-1 for
  normalized metrics)
- **`filter_v`**: If TRUE, only compute distances within V-gene groups
  (dramatic speedup for large datasets)
- **`method`**: Distance metric (`"normalized_levenshtein"`,
  `"levenshtein"`, `"hamming"`)

## Network Metrics

``` r
s <- summarize_network(g_weighted,
                       metrics = c("basic", "degree", "clustering"))
s
#> immNephila Network Summary
#> ------------------------------ 
#> Nodes: 94 
#> Edges: 4371 
#> Density: 1 
#> Components: 1 
#> Mean degree: 93
```

### Identify Hub Nodes

``` r
hubs <- public_hubs(g_weighted, top_n = 5)
hubs[, c("name", "degree", "cdr3_aa")]
#>   name degree           cdr3_aa
#> 1    1     93 CASAPQFKSMLLAWTQF
#> 2    2     93 CASAPQFCSMLLAWTQF
#> 3    3     93 CASAQQFKSMLLAWTQF
#> 4    4     93 CASRGRMFSTTVCGGGF
#> 5    5     93 CASRGRGFSTYVCGGGF
```

## Visualization

``` r
plot_network(g_weighted, 
             size_by = "degree", 
             title = "Patient 01 Pre-Treatment")
```

![](immNephila-introduction_files/figure-html/plot-network-1.png)

``` r
plot_degree_distribution(g_weighted)
```

![](immNephila-introduction_files/figure-html/plot-degree-1.png)

``` r
plot_edge_weight_distribution(g_weighted, 
                              title = "Edge Weight Distribution")
```

![](immNephila-introduction_files/figure-html/plot-weights-1.png)

## Comparing Networks

``` r
s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
s2 <- nephila_example[nephila_example$sample_id == "patient_04_pre", ]

g1 <- build_network(s1, 
                    threshold = 0.15, 
                    filter_v = FALSE, 
                    verbose = FALSE)
g2 <- build_network(s2, 
                    threshold = 0.15, 
                    filter_v = FALSE, 
                    verbose = FALSE)

comp <- compare_networks(stable = g1, 
                         rejection = g2, 
                         metrics = "basic")
comp
#>     network n_nodes n_edges density n_components largest_component_fraction
#> 1    stable      94    4371       1            1                          1
#> 2 rejection      89    3916       1            1                          1
#>   mean_degree median_degree degree_entropy
#> 1          93            93              0
#> 2          88            88              0
```

## Multi-Resolution PAGA Analysis

PAGA (Partition-based Graph Abstraction) creates a coarse-grained
summary of the network where each node is a community and edges
represent inter-community connectivity exceeding random expectation.

``` r
comm <- detect_communities(g_weighted, 
                           resolution = 1.0,
                           objective = "modularity")
comm
#> immNephila Communities
#> ------------------------- 
#> Method: leiden 
#> Resolution: 1 
#> Communities: 6 
#> Modularity: -0.0088 
#> Sizes: 22, 20, 16, 16, 11, 9
```

``` r
pc <- paga_connectivity(g_weighted, 
                        comm$membership)
pg <- build_paga_graph(g_weighted, 
                       comm$membership, 
                       threshold = 0.5)
pg
#> IGRAPH fdfbc39 UN-- 6 0 -- 
#> + attr: threshold (g/n), n_fine_nodes (g/n), n_fine_edges (g/n), name
#> | (v/c), community_id (v/n), size (v/n), mean_count (v/n),
#> | degree_entropy (v/n), connectivity (e/n)
#> + edges from fdfbc39 (vertex names):
```

### Multi-Resolution Features

``` r
mr <- multires_paga_features(g_weighted,
                             resolutions = c(0.1, 1.0),
                             objective = "modularity",
                             threshold = 0.5)
mr
#> immNephila Multi-Resolution PAGA Features
#> ---------------------------------------- 
#> resolution_0.1: 1 communities
#> resolution_1: 5 communities
#> Hierarchical consistency (ARI):
#>   0
```

### Hierarchical Consistency

``` r
m1 <- c(1, 1, 1, 2, 2, 2)
m2 <- c(1, 1, 2, 2, 3, 3)
hierarchical_consistency(m1, 
                         m2, 
                         method = "ari")
#> [1] 0.2424242
```

### Class Diversity

Leinster-Cobbold class diversity generalizes Hill numbers by
incorporating a similarity matrix. When sequences are similar, they
contribute less to diversity than equally abundant but dissimilar
sequences.

``` r
counts <- c(a = 10, b = 5, c = 3, d = 1)
class_diversity(counts, q = c(0, 1, 2, Inf))
#>       q0       q1       q2     qInf 
#> 4.000000 3.112887 2.674074 1.900000
```

## Optimal Transport for Repertoire Comparison

Optimal transport compares entire repertoire distributions over a shared
reference graph without lossy feature extraction.

### Build Reference Graph

``` r
rg <- build_reference_graph(nephila_example, 
                            threshold = 0.15,
                            filter_v = FALSE, 
                            verbose = FALSE)
rg
#> IGRAPH b3e39e2 UNW- 785 307720 -- 
#> + attr: weight_mode (g/c), threshold (g/n), method (g/c),
#> | n_input_sequences (g/n), filter_v (g/l), build_date (g/c),
#> | immNephila_version (g/c), name (v/c), cdr3_aa (v/c), count (v/n),
#> | seq_length (v/n), samples (v/x), distance (e/n), weight (e/n)
#> + edges from b3e39e2 (vertex names):
#>  [1] 65--66  65--67  65--68  65--69  65--70  65--71  65--72  65--73  65--74 
#> [10] 65--75  65--76  65--77  65--78  65--79  65--80  65--81  65--82  65--83 
#> [19] 65--84  65--85  65--86  65--87  65--88  65--89  65--90  65--91  65--92 
#> [28] 65--93  65--94  65--95  65--96  65--97  65--98  65--99  65--100 65--101
#> [37] 65--102 65--103 65--104 65--105 65--106 65--107 65--108 65--109 65--110
#> + ... omitted several edges
```

### Map Distributions and Compute Distances

``` r
# Compute transport cost matrix
dm <- compute_graph_distances(rg, 
                              sparse = FALSE)

# Map samples
pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]

d_pre <- map_repertoire_distribution(pre, rg)
d_post <- map_repertoire_distribution(post, rg)

# Wasserstein distance
w <- repertoire_wasserstein(d_pre, 
                            d_post, 
                            dm,
                            method = "sinkhorn", 
                            epsilon = 0.1)
cat("Wasserstein distance:", w$distance, "\n")
#> Wasserstein distance: 0.8981136
```

### Longitudinal Transport Decomposition

``` r
lt <- longitudinal_transport(d_pre, 
                             d_post, 
                             dm,
                             method = "sinkhorn", 
                             epsilon = 0.1)
lt
#> immNephila Transport Result
#> ------------------------------ 
#> Total Wasserstein cost: 0.8981 
#> Persistent fraction: 0.102 
#> Short-range fraction: 1 
#> Long-range fraction: 0
```

### Transport Features

``` r
tf <- transport_features(lt)
tf
#>    total_wasserstein  persistent_fraction short_range_fraction 
#>         8.981136e-01         1.018864e-01         1.000000e+00 
#>  long_range_fraction         flow_entropy             max_flow 
#>         0.000000e+00         1.230576e+01         1.018864e-02 
#>       n_active_flows 
#>         8.460000e+03
```

## Filtering and Export

``` r
g_filt <- filter_network(g_weighted, 
                         min_degree = 2)
cat("Filtered:", igraph::vcount(g_filt), "nodes,",
    igraph::ecount(g_filt), "edges\n")
#> Filtered: 94 nodes, 4371 edges
```

``` r
export_graphml(g_weighted, "my_network.graphml")
export_edge_list(g_weighted, "my_edges.csv")
```

## Session Info

``` r
sessionInfo()
#> R version 4.5.3 (2026-03-11)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.3 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] immNephila_0.99.0 BiocStyle_2.38.0 
#> 
#> loaded via a namespace (and not attached):
#>  [1] tidyselect_1.2.1            viridisLite_0.4.3          
#>  [3] dplyr_1.2.0                 farver_2.1.2               
#>  [5] viridis_0.6.5               S7_0.2.1                   
#>  [7] ggraph_2.2.2                fastmap_1.2.0              
#>  [9] SingleCellExperiment_1.32.0 tweenr_2.0.3               
#> [11] digest_0.6.39               lifecycle_1.0.5            
#> [13] magrittr_2.0.4              compiler_4.5.3             
#> [15] rlang_1.1.7                 sass_0.4.10                
#> [17] tools_4.5.3                 igraph_2.2.2               
#> [19] yaml_2.3.12                 data.table_1.18.2.1        
#> [21] knitr_1.51                  labeling_0.4.3             
#> [23] S4Arrays_1.10.1             graphlayouts_1.2.3         
#> [25] DelayedArray_0.36.0         xml2_1.5.2                 
#> [27] RColorBrewer_1.1-3          abind_1.4-8                
#> [29] withr_3.0.2                 purrr_1.2.1                
#> [31] BiocGenerics_0.56.0         desc_1.4.3                 
#> [33] grid_4.5.3                  polyclip_1.10-7            
#> [35] hash_2.2.6.4                stats4_4.5.3               
#> [37] ggplot2_4.0.2               scales_1.4.0               
#> [39] MASS_7.3-65                 SummarizedExperiment_1.40.0
#> [41] cli_3.6.5                   rmarkdown_2.30             
#> [43] ragg_1.5.1                  generics_0.1.4             
#> [45] stringdist_0.9.17           httr_1.4.8                 
#> [47] immApex_1.4.3               cachem_1.1.0               
#> [49] ggforce_0.5.0               stringr_1.6.0              
#> [51] parallel_4.5.3              rvest_1.0.5                
#> [53] BiocManager_1.30.27         XVector_0.50.0             
#> [55] matrixStats_1.5.0           vctrs_0.7.1                
#> [57] Matrix_1.7-4                jsonlite_2.0.0             
#> [59] IRanges_2.44.0              S4Vectors_0.48.0           
#> [61] ggrepel_0.9.7               systemfonts_1.3.2          
#> [63] tidyr_1.3.2                 jquerylib_0.1.4            
#> [65] glue_1.8.0                  pkgdown_2.2.0              
#> [67] stringi_1.8.7               gtable_0.3.6               
#> [69] GenomicRanges_1.62.1        tibble_3.3.1               
#> [71] pillar_1.11.1               htmltools_0.5.9            
#> [73] Seqinfo_1.0.0               R6_2.6.1                   
#> [75] textshaping_1.0.5           tidygraph_1.3.1            
#> [77] evaluate_1.0.5              lattice_0.22-9             
#> [79] Biobase_2.70.0              memoise_2.0.1              
#> [81] bslib_0.10.0                Rcpp_1.1.1                 
#> [83] gridExtra_2.3               SparseArray_1.10.9         
#> [85] xfun_0.56                   fs_1.6.7                   
#> [87] MatrixGenerics_1.22.0       pkgconfig_2.0.3
```
