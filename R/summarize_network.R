#' Summarize network properties
#'
#' @description This function calculates and returns a summary of the network,
#' including metrics like node and edge counts, density, and number of components.
#'
#' @param g An igraph object.
#'
#' @return A named list containing network summary statistics.
#' @export
#'
#' @importFrom igraph vcount ecount edge_density components is_igraph
#'
#' @examples
#' # Example usage (to be added)
summarize_network <- function(g) {
  if (!igraph::is_igraph(g)) {
    stop("Input must be an igraph object.")
  }

  summary_stats <- list(
    nodes = igraph::vcount(g),
    edges = igraph::ecount(g),
    density = igraph::edge_density(g),
    components = igraph::components(g)$no
  )

  return(summary_stats)
}
