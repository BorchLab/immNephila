#' Plot an UpSet plot of network layers
#'
#' @description This function generates an UpSet plot to visualize the
#' intersections of different layers in the multilayer network.
#'
#' @param g An igraph object.
#'
#' @return An UpSet plot.
#' @export
#'
#' @importFrom UpSetR upset
#' @importFrom igraph E as_data_frame
#'
#' @examples
#' # Example usage (to be added)
plot_upset <- function(g) {
  if (!requireNamespace("UpSetR", quietly = TRUE)) {
    stop("Package 'UpSetR' is needed for this function. Please install it.", call. = FALSE)
  }
  if (!igraph::is_igraph(g)) {
    stop("Input must be an igraph object.")
  }

  edge_df <- igraph::as_data_frame(g, what = "edges")

  layer_list <- split(edge_df$from, edge_df$layer)
  layer_list <- lapply(layer_list, unique)

  # Helper function to convert list to UpSetR format
  fromList <- function (input) {
    elements <- unique(unlist(input))
    data <- unlist(lapply(input, function(x) {
        x <- as.vector(match(elements, x))
        x[is.na(x)] <- 0
        x[x > 0] <- 1
        return(x)
    }))
    data.frame(matrix(data, ncol = length(input), byrow = F))
  }

  UpSetR::upset(fromList(layer_list), order.by = "freq")
}
