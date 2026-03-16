#' Summarize network topology
#'
#' Compute comprehensive topological summary statistics from an immNephila
#' network.
#'
#' @param graph An igraph object (typically from [build_network()]).
#' @param metrics Character vector of metric categories to compute:
#'   `"basic"`, `"degree"`, `"clustering"`, `"centrality"`, `"community"`.
#' @param community_method Community detection algorithm for community
#'   metrics: `"leiden"`, `"louvain"`, or `"walktrap"`.
#' @param resolution Resolution parameter for Leiden/Louvain.
#' @param normalize_by_size Logical. If TRUE, normalize metrics by
#'   network size (log(n_nodes) correction).
#'
#' @return A named list of class `"immNephila_summary"` with metric
#'   categories as elements.
#'
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' s <- summarize_network(g, metrics = "basic")
#' s
summarize_network <- function(graph,
                              metrics = c("basic", "degree", "clustering",
                                          "centrality", "community"),
                              community_method = c("leiden", "louvain",
                                                    "walktrap"),
                              resolution = 1.0,
                              normalize_by_size = TRUE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  metrics <- match.arg(metrics, several.ok = TRUE)
  community_method <- match.arg(community_method)

  n <- igraph::vcount(graph)
  m <- igraph::ecount(graph)
  result <- list()

  # Basic metrics
  if ("basic" %in% metrics) {
    comp <- igraph::components(graph)
    deg <- igraph::degree(graph)
    result$basic <- list(
      n_nodes = n,
      n_edges = m,
      density = igraph::edge_density(graph),
      n_components = comp$no,
      largest_component_fraction = max(comp$csize) / n,
      mean_degree = mean(deg),
      median_degree = median(deg),
      degree_entropy = shannon_entropy(tabulate(deg + 1))
    )
  }

  # Degree metrics
  if ("degree" %in% metrics) {
    deg <- igraph::degree(graph)
    deg_tab <- table(deg)
    hub_threshold <- mean(deg) + 2 * sd(deg)
    result$degree <- list(
      degree_distribution = deg_tab,
      degree_gini = gini_coefficient(deg),
      degree_assortativity = tryCatch(
        igraph::assortativity_degree(graph),
        error = function(e) NA_real_
      ),
      max_degree = max(deg),
      hub_count = sum(deg > hub_threshold)
    )
  }

  # Clustering metrics
  if ("clustering" %in% metrics) {
    result$clustering <- list(
      global_transitivity = igraph::transitivity(graph, type = "global"),
      mean_local_transitivity = mean(
        igraph::transitivity(graph, type = "local"), na.rm = TRUE
      ),
      clustering_coefficient = igraph::transitivity(graph, type = "global")
    )
  }

  # Centrality metrics
  if ("centrality" %in% metrics) {
    btwn <- igraph::betweenness(graph, normalized = TRUE)
    cls <- tryCatch(
      igraph::closeness(graph, normalized = TRUE),
      warning = function(w) igraph::closeness(graph, normalized = TRUE)
    )
    pr <- igraph::page_rank(graph)$vector

    result$centrality <- list(
      mean_betweenness = mean(btwn),
      mean_closeness = mean(cls, na.rm = TRUE),
      mean_pagerank = mean(pr),
      pagerank_entropy = shannon_entropy(pr),
      betweenness_centralization = max(btwn) - mean(btwn)
    )
  }

  # Community metrics
  if ("community" %in% metrics) {
    comm <- .detect_communities_internal(graph, community_method, resolution)
    mem <- comm$membership
    sizes <- table(mem)
    mod <- tryCatch(
      igraph::modularity(graph, mem),
      error = function(e) NA_real_
    )
    result$community <- list(
      n_communities = length(unique(mem)),
      modularity = mod,
      community_size_distribution = sizes,
      community_size_entropy = shannon_entropy(as.numeric(sizes)),
      community_size_gini = gini_coefficient(as.numeric(sizes))
    )
  }

  class(result) <- "immNephila_summary"
  result
}


#' @export
print.immNephila_summary <- function(x, ...) {
  cat("immNephila Network Summary\n")
  cat(strrep("-", 30), "\n")
  if (!is.null(x$basic)) {
    cat("Nodes:", x$basic$n_nodes, "\n")
    cat("Edges:", x$basic$n_edges, "\n")
    cat("Density:", round(x$basic$density, 4), "\n")
    cat("Components:", x$basic$n_components, "\n")
    cat("Mean degree:", round(x$basic$mean_degree, 2), "\n")
  }
  if (!is.null(x$community)) {
    cat("Communities:", x$community$n_communities, "\n")
    cat("Modularity:", round(x$community$modularity, 4), "\n")
  }
  invisible(x)
}


#' Internal community detection wrapper
#' @noRd
.detect_communities_internal <- function(graph, method, resolution) {
  if (method == "leiden") {
    igraph::cluster_leiden(graph, resolution = resolution,
                           objective_function = "modularity")
  } else if (method == "louvain") {
    igraph::cluster_louvain(graph, resolution = resolution)
  } else {
    igraph::cluster_walktrap(graph)
  }
}


#' Compare topological features between networks
#'
#' @param ... igraph objects to compare.
#' @param graphs Alternatively, a named list of igraph objects.
#' @param metrics Character vector of metric categories.
#' @param test Statistical test: `"none"` or `"permutation"`.
#' @param n_perm Number of permutations if `test = "permutation"`.
#'
#' @return A data.frame with one row per network and columns for each metric.
#' @export
#'
#' @examples
#' data(nephila_example)
#' s1 <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' s2 <- nephila_example[nephila_example$sample_id == "patient_02_pre", ]
#' g1 <- build_network(s1, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' g2 <- build_network(s2, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' compare_networks(g1, g2, metrics = "basic")
compare_networks <- function(...,
                             graphs = NULL,
                             metrics = c("basic", "degree", "clustering",
                                         "centrality", "community"),
                             test = c("none", "permutation"),
                             n_perm = 1000) {
  test <- match.arg(test)

  if (is.null(graphs)) {
    graphs <- list(...)
    if (is.null(names(graphs))) {
      names(graphs) <- paste0("network_", seq_along(graphs))
    }
  }

  if (length(graphs) < 2) {
    stop("At least two networks are required for comparison.", call. = FALSE)
  }

  summaries <- lapply(graphs, summarize_network, metrics = metrics)

  # Flatten each summary into a named vector
  rows <- lapply(summaries, function(s) {
    flat <- list()
    for (cat_name in names(s)) {
      cat_vals <- s[[cat_name]]
      for (nm in names(cat_vals)) {
        if (!is.table(cat_vals[[nm]]) && is.numeric(cat_vals[[nm]])) {
          flat[[nm]] <- cat_vals[[nm]]
        }
      }
    }
    unlist(flat)
  })

  # Combine into data.frame
  all_names <- unique(unlist(lapply(rows, names)))
  df <- as.data.frame(do.call(rbind, lapply(rows, function(r) {
    r[all_names]
  })))
  names(df) <- all_names
  df$network <- names(graphs)
  df <- df[, c("network", setdiff(names(df), "network"))]
  rownames(df) <- NULL
  df
}


#' Identify hub nodes in a network
#'
#' Find highly connected nodes with degree above a threshold.
#'
#' @param graph An igraph object.
#' @param min_degree Minimum degree to qualify as a hub. If NULL,
#'   defaults to mean + 2*SD of the degree distribution.
#' @param top_n Maximum number of hubs to return (sorted by degree).
#' @param return_subgraph Logical. If TRUE, also return the induced
#'   subgraph of hubs.
#'
#' @return A data.frame of hub nodes with columns: `name`, `degree`,
#'   `betweenness`, `pagerank`, and any available vertex attributes
#'   (`cdr3_aa`, `v_gene`, `count`).
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' public_hubs(g, top_n = 5)
public_hubs <- function(graph,
                        min_degree = NULL,
                        top_n = 20,
                        return_subgraph = FALSE) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }

  deg <- igraph::degree(graph)
  if (is.null(min_degree)) {
    min_degree <- mean(deg) + 2 * sd(deg)
  }
  if (!is.numeric(min_degree) || length(min_degree) != 1) {
    stop("`min_degree` must be a single numeric value.", call. = FALSE)
  }

  hub_idx <- which(deg >= min_degree)
  if (length(hub_idx) == 0) {
    return(data.frame(name = character(0), degree = integer(0),
                      betweenness = numeric(0), pagerank = numeric(0)))
  }

  btwn <- igraph::betweenness(graph, normalized = TRUE)
  pr <- igraph::page_rank(graph)$vector

  df <- data.frame(
    name = igraph::V(graph)$name[hub_idx],
    degree = deg[hub_idx],
    betweenness = btwn[hub_idx],
    pagerank = pr[hub_idx],
    stringsAsFactors = FALSE
  )

  # Add available vertex attributes
  for (attr_name in c("cdr3_aa", "v_gene", "count")) {
    vals <- igraph::vertex_attr(graph, attr_name)
    if (!is.null(vals)) {
      df[[attr_name]] <- vals[hub_idx]
    }
  }

  df <- df[order(-df$degree), ]
  df <- head(df, top_n)
  rownames(df) <- NULL

  if (return_subgraph) {
    sg <- igraph::induced_subgraph(graph, hub_idx)
    attr(df, "subgraph") <- sg
  }

  df
}
