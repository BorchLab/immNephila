#' Export network to GraphML format
#'
#' @param graph An igraph object.
#' @param path Output file path (should end in `.graphml`).
#' @param include_attributes Logical. Include vertex/edge attributes?
#'
#' @return The file path (invisibly).
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' tmp <- tempfile(fileext = ".graphml")
#' export_graphml(g, tmp)
export_graphml <- function(graph, path, include_attributes = TRUE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  if (!is.character(path) || length(path) != 1) {
    stop("`path` must be a single character string.", call. = FALSE)
  }
  igraph::write_graph(graph, path, format = "graphml")
  invisible(path)
}


#' Export network as edge list
#'
#' @param graph An igraph object.
#' @param path Output file path.
#' @param format Output format: `"csv"` or `"tsv"`.
#'
#' @return The file path (invisibly).
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' tmp <- tempfile(fileext = ".csv")
#' export_edge_list(g, tmp)
export_edge_list <- function(graph, path, format = c("csv", "tsv")) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  format <- match.arg(format)

  el <- igraph::as_data_frame(graph, what = "edges")
  sep <- if (format == "csv") "," else "\t"
  utils::write.table(el, file = path, sep = sep, row.names = FALSE,
                     quote = FALSE)
  invisible(path)
}


#' Read a network from file
#'
#' @param path File path to read.
#' @param format File format: `"graphml"`, `"csv"`, or `"rds"`.
#'
#' @return An igraph object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' tmp <- tempfile(fileext = ".graphml")
#' export_graphml(g, tmp)
#' g2 <- read_network(tmp, format = "graphml")
read_network <- function(path, format = c("graphml", "csv", "rds")) {
  format <- match.arg(format)

  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }

  if (format == "graphml") {
    igraph::read_graph(path, format = "graphml")
  } else if (format == "rds") {
    g <- readRDS(path)
    if (!igraph::is_igraph(g)) {
      stop("RDS file does not contain an igraph object.", call. = FALSE)
    }
    g
  } else if (format == "csv") {
    el <- utils::read.csv(path, stringsAsFactors = FALSE)
    igraph::graph_from_data_frame(el, directed = FALSE)
  }
}
