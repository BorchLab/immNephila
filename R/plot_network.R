#' Plot a layer of the TCR network
#'
#' @description This function visualizes a specified layer of the multilayer
#' TCR network using ggplot2 and ggraph.
#'
#' @param g An igraph object.
#' @param layer The network layer to plot (e.g., "tcr_tcr"). If NULL, all layers are plotted.
#' @param color_by_type A logical indicating whether to color nodes by their 'type' attribute.
#'
#' @return A ggplot object representing the network plot.
#' @export
#'
#' @importFrom igraph E V E<- V<- vertex_attr edge_attr subgraph.edges is_igraph
#' @importFrom ggraph ggraph geom_edge_fan geom_node_point theme_graph
#' @importFrom ggplot2 aes scale_color_manual
#' @importFrom scales hue_pal
#' @importFrom rlang .data
#'
#' @param layout The layout algorithm to use from ggraph. Defaults to "fr".
#' @examples
#' # Example usage (to be added)
plot_network <- function(g, layer = "tcr_tcr", color_by_type = TRUE, layout = "fr") {
  if (!requireNamespace("ggraph", quietly = TRUE)) {
    stop("Package 'ggraph' is needed for this function. Please install it.", call. = FALSE)
  }
  if (!igraph::is_igraph(g)) {
    stop("Input must be an igraph object.")
  }

  plot_g <- g
  if (!is.null(layer)) {
    edges_to_keep <- igraph::E(g)[igraph::E(g)$layer == layer]
    if (length(edges_to_keep) == 0) {
        message("No edges found for layer: ", layer)
        return(invisible(NULL))
    }
    plot_g <- igraph::subgraph.edges(g, eids = edges_to_keep, delete.vertices = TRUE)
  }

  p <- ggraph::ggraph(plot_g, layout = layout) +
    ggraph::geom_edge_fan(ggplot2::aes(color = .data$type, alpha = .data$weight), width = 0.5) +
    ggraph::theme_graph()

  if (color_by_type && "type" %in% names(igraph::vertex_attr(plot_g))) {
    p <- p + ggraph::geom_node_point(ggplot2::aes(color = .data$type), size = 3)
  } else {
    p <- p + ggraph::geom_node_point(size = 3)
  }

  return(p)
}
