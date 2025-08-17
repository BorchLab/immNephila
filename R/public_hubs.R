#' Find public hubs in the TCR network
#'
#' @description This function identifies highly connected nodes (hubs) in the network.
#'
#' @param g An igraph object.
#' @param min_degree The minimum degree for a node to be considered a hub.
#'
#' @return A data frame listing the hub nodes and their properties.
#' @export
#'
#' @importFrom igraph degree is_igraph V
#'
#' @examples
#' # Example usage (to be added)
public_hubs <- function(g, min_degree) {
  if (!igraph::is_igraph(g)) {
    stop("Input must be an igraph object.")
  }
  if (!is.numeric(min_degree) || length(min_degree) != 1 || min_degree < 0) {
    stop("`min_degree` must be a single non-negative number.")
  }

  degrees <- igraph::degree(g)
  hub_indices <- which(degrees >= min_degree)

  if (length(hub_indices) == 0) {
    return(data.frame())
  }

  hub_names <- names(igraph::V(g))[hub_indices]
  if (is.null(hub_names)) {
    hub_names <- as.character(hub_indices)
  }

  hub_df <- data.frame(
    name = hub_names,
    degree = degrees[hub_indices],
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  return(hub_df)
}
