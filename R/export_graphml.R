#' Export network to GraphML format
#'
#' @description This function exports the network graph to a GraphML file,
#' which can be used with external visualization software like Cytoscape or Gephi.
#'
#' @param g An igraph object.
#' @param path The file path to save the GraphML file to.
#'
#' @return Invisibly returns the path to the saved file.
#' @export
#'
#' @importFrom igraph write_graph is_igraph
#'
#' @examples
#' # Example usage (to be added)
export_graphml <- function(g, path) {
  if (!igraph::is_igraph(g)) {
    stop("Input must be an igraph object.")
  }
  if (!is.character(path) || length(path) != 1) {
    stop("`path` must be a single character string.")
  }

  igraph::write_graph(g, file = path, format = "graphml")

  return(invisible(path))
}
