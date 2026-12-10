#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib immNephila, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom data.table data.table as.data.table setDT := .N .SD
#' @importFrom Matrix Matrix sparseMatrix
#' @importFrom igraph graph_from_data_frame make_empty_graph V V<- E E<-
#'   vcount ecount degree edge_density components is_igraph vertex_attr
#'   edge_attr graph_attr graph_attr<- vertex_attr<- edge_attr<-
#'   cluster_leiden cluster_louvain cluster_walktrap membership
#'   delete_vertices induced_subgraph subgraph.edges write_graph
#'   read_graph distances betweenness closeness page_rank transitivity
#'   graph.union simplify as_data_frame is_directed set_graph_attr
#'   modularity delete_edges which_mutual as_adjacency_matrix
#' @importFrom stringdist stringdistmatrix
#' @importFrom immApex buildNetwork
#' @importFrom ggplot2 ggplot aes geom_bar geom_histogram geom_line
#'   geom_point labs theme_minimal scale_x_log10 scale_y_log10
#'   scale_color_manual scale_size_continuous ggtitle theme element_text
#' @importFrom ggraph ggraph geom_edge_link geom_edge_fan geom_node_point
#'   geom_node_text theme_graph create_layout
#' @importFrom rlang .data
#' @importFrom stats setNames median sd var phyper p.adjust
#' @importFrom utils packageVersion head
## usethis namespace: end
NULL
