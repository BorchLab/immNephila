#' Identify communities and potential epitopes
#'
#' @description This function applies a community detection algorithm to the
#' network to identify clusters of related TCRs, which may correspond to
#' specific epitopes.
#'
#' @param g An igraph object, as produced by \code{\link{build_multilayer_network}}.
#' @param method The community detection algorithm to use. Defaults to "leiden".
#'
#' @return An igraph object with a new "community" vertex attribute.
#' @export
#'
#' @importFrom igraph V<- cluster_leiden is_igraph membership
#'
#' @examples
#' # Example usage (to be added)
community_epitope <- function(g, method = "leiden") {
  if (!igraph::is_igraph(g)) {
    stop("Input must be an igraph object.")
  }

  if (method == "leiden") {
    communities <- igraph::cluster_leiden(g)
    igraph::V(g)$community <- igraph::membership(communities)
  } else {
    stop("Method '", method, "' is not supported. Please use 'leiden'.")
  }

  return(g)
}
