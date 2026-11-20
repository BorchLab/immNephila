#' Plot a TCR sequence-similarity network
#'
#' @param graph An igraph object from [build_network()].
#' @param color_by Vertex attribute name to map to node color. NULL for
#'   uniform color.
#' @param size_by Vertex attribute or `"degree"` to map to node size.
#' @param layout Graph layout algorithm name (e.g., `"fr"`, `"kk"`,
#'   `"stress"`).
#' @param edge_alpha Edge transparency (0-1).
#' @param node_size_range Numeric vector of length 2, min/max node sizes.
#' @param show_labels Logical. Show node name labels?
#' @param max_nodes Maximum nodes to display. If exceeded, samples the
#'   largest connected component with a warning.
#' @param highlight_hubs Logical. Highlight hub nodes?
#' @param title Plot title.
#'
#' @return A ggplot/ggraph object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' \donttest{plot_network(g)}
plot_network <- function(graph,
                         color_by = NULL,
                         size_by = "degree",
                         layout = "fr",
                         edge_alpha = 0.3,
                         node_size_range = c(1, 6),
                         show_labels = FALSE,
                         max_nodes = 5000,
                         highlight_hubs = FALSE,
                         title = NULL) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }

  n <- igraph::vcount(graph)
  if (n > max_nodes) {
    warning("Network has ", n, " nodes (> max_nodes = ", max_nodes,
            "). Subsampling largest component.", call. = FALSE)
    comp <- igraph::components(graph)
    largest <- which.max(comp$csize)
    keep <- which(comp$membership == largest)
    if (length(keep) > max_nodes) keep <- keep[seq_len(max_nodes)]
    graph <- igraph::induced_subgraph(graph, keep)
  }

  # Compute size attribute
  if (size_by == "degree") {
    igraph::V(graph)$plot_size <- igraph::degree(graph)
  } else if (size_by %in% igraph::vertex_attr_names(graph)) {
    igraph::V(graph)$plot_size <- as.numeric(igraph::vertex_attr(graph,
                                                                   size_by))
  } else {
    igraph::V(graph)$plot_size <- 1
  }

  # Validate color_by
  if (!is.null(color_by) && !color_by %in% igraph::vertex_attr_names(graph)) {
    stop("'", color_by, "' is not a vertex attribute.", call. = FALSE)
  }

  p <- ggraph::ggraph(graph, layout = layout)

  # Edges
  if (igraph::ecount(graph) > 0) {
    p <- p + ggraph::geom_edge_link(alpha = edge_alpha)
  }

  # Nodes
  if (!is.null(color_by)) {
    p <- p + ggraph::geom_node_point(
      ggplot2::aes(size = .data$plot_size, color = .data[[color_by]])
    )
  } else {
    p <- p + ggraph::geom_node_point(
      ggplot2::aes(size = .data$plot_size),
      color = "steelblue"
    )
  }

  p <- p + ggplot2::scale_size_continuous(range = node_size_range)

  if (show_labels) {
    p <- p + ggraph::geom_node_text(ggplot2::aes(label = .data$name),
                                     repel = TRUE, size = 2)
  }

  p <- p + ggraph::theme_graph(base_family = "")
  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}


#' Plot degree distribution
#'
#' @param graph An igraph object.
#' @param log_scale Logical. Use log-log scale?
#' @param fit_power_law Logical. Overlay a power-law fit?
#' @param title Plot title.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' \donttest{plot_degree_distribution(g)}
plot_degree_distribution <- function(graph,
                                     log_scale = TRUE,
                                     fit_power_law = FALSE,
                                     title = NULL) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }

  deg <- igraph::degree(graph)
  deg_df <- as.data.frame(table(degree = deg))
  deg_df$degree <- as.numeric(as.character(deg_df$degree))
  deg_df$Freq <- as.numeric(deg_df$Freq)

  p <- ggplot2::ggplot(deg_df, ggplot2::aes(x = .data$degree,
                                              y = .data$Freq)) +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "Degree", y = "Count") +
    ggplot2::theme_minimal()

  if (log_scale) {
    # Filter out zeros for log scale
    deg_df <- deg_df[deg_df$degree > 0 & deg_df$Freq > 0, ]
    p <- ggplot2::ggplot(deg_df, ggplot2::aes(x = .data$degree,
                                                y = .data$Freq)) +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_x_log10() +
      ggplot2::scale_y_log10() +
      ggplot2::labs(x = "Degree (log)", y = "Count (log)") +
      ggplot2::theme_minimal()
  }

  if (fit_power_law && log_scale) {
    deg_nonzero <- deg[deg > 0]
    if (length(deg_nonzero) > 0) {
      fit <- tryCatch(
        igraph::fit_power_law(deg_nonzero),
        error = function(e) NULL
      )
      if (!is.null(fit)) {
        p <- p + ggplot2::geom_line(
          data = deg_df,
          ggplot2::aes(x = .data$degree,
                       y = nrow(deg_df) * .data$degree^(-fit$alpha)),
          color = "red", linetype = "dashed"
        )
      }
    }
  }

  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}


#' Plot edge weight distribution
#'
#' @param graph An igraph object with weighted edges.
#' @param bins Number of histogram bins.
#' @param title Plot title.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, weight_mode = "weighted", threshold = 0.15,
#'                    filter_v = FALSE, verbose = FALSE)
#' \donttest{plot_edge_weight_distribution(g)}
plot_edge_weight_distribution <- function(graph,
                                          bins = 50,
                                          title = NULL) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }

  wm <- igraph::graph_attr(graph, "weight_mode")
  if (!is.null(wm) && wm == "binary") {
    warning("This is a binary network; edge weight distribution is trivial.",
            call. = FALSE)
  }

  weights <- igraph::E(graph)$weight
  if (is.null(weights) || length(weights) == 0) {
    warning("No edge weights found.", call. = FALSE)
    return(ggplot2::ggplot() + ggplot2::theme_void())
  }

  df <- data.frame(weight = weights)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$weight)) +
    ggplot2::geom_histogram(bins = bins, fill = "steelblue", color = "white") +
    ggplot2::labs(x = "Edge Weight", y = "Count") +
    ggplot2::theme_minimal()

  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}


#' Plot a PAGA graph
#'
#' @param paga_graph An igraph object representing a PAGA graph from
#'   [build_paga_graph()].
#' @param color_by Vertex attribute for node coloring. Default `"size"`.
#' @param node_size_by Vertex attribute for node sizing. Default `"size"`.
#' @param edge_width_by Edge attribute for edge width. Default
#'   `"connectivity"`.
#' @param layout Graph layout algorithm.
#' @param show_labels Logical. Show node labels?
#' @param label_by Vertex attribute for labels.
#' @param title Plot title.
#' @param min_edge_connectivity Minimum connectivity to show an edge.
#'
#' @return A ggraph object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE,
#'                    verbose = FALSE)
#' comm <- detect_communities(g, resolution = 0.5)
#' pg <- build_paga_graph(g, comm$membership)
#' \donttest{plot_paga_graph(pg)}
plot_paga_graph <- function(paga_graph,
                            color_by = "size",
                            node_size_by = "size",
                            edge_width_by = "connectivity",
                            layout = "fr",
                            show_labels = TRUE,
                            label_by = "community_id",
                            title = NULL,
                            min_edge_connectivity = NULL) {
  if (!igraph::is_igraph(paga_graph)) {
    stop("`paga_graph` must be an igraph object.", call. = FALSE)
  }

  if (!is.null(min_edge_connectivity)) {
    conn <- igraph::E(paga_graph)$connectivity
    if (!is.null(conn)) {
      keep <- which(conn >= min_edge_connectivity)
      paga_graph <- igraph::subgraph.edges(paga_graph, keep,
                                            delete.vertices = FALSE)
    }
  }

  p <- ggraph::ggraph(paga_graph, layout = layout)

  if (igraph::ecount(paga_graph) > 0 &&
      edge_width_by %in% igraph::edge_attr_names(paga_graph)) {
    p <- p + ggraph::geom_edge_link(
      ggplot2::aes(width = .data[[edge_width_by]]),
      alpha = 0.5
    )
  } else if (igraph::ecount(paga_graph) > 0) {
    p <- p + ggraph::geom_edge_link(alpha = 0.5)
  }

  if (color_by %in% igraph::vertex_attr_names(paga_graph) &&
      node_size_by %in% igraph::vertex_attr_names(paga_graph)) {
    p <- p + ggraph::geom_node_point(
      ggplot2::aes(size = .data[[node_size_by]],
                   color = .data[[color_by]])
    )
  } else if (node_size_by %in% igraph::vertex_attr_names(paga_graph)) {
    p <- p + ggraph::geom_node_point(
      ggplot2::aes(size = .data[[node_size_by]]),
      color = "steelblue"
    )
  } else {
    p <- p + ggraph::geom_node_point(color = "steelblue", size = 5)
  }

  if (show_labels && label_by %in% igraph::vertex_attr_names(paga_graph)) {
    p <- p + ggraph::geom_node_text(
      ggplot2::aes(label = .data[[label_by]]),
      repel = TRUE, size = 3
    )
  }

  p <- p + ggraph::theme_graph(base_family = "")
  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}


#' Plot transport plan on a network
#'
#' Visualize the optimal transport coupling on the network or PAGA graph.
#'
#' @param transport_result Output of [longitudinal_transport()].
#' @param ref_graph Reference graph (igraph).
#' @param paga_graph Optional PAGA graph for coarse-grained visualization.
#' @param membership Optional community assignments.
#' @param top_flows Number of top flows to display.
#' @param min_flow Minimum flow magnitude to display.
#' @param layout Graph layout algorithm.
#' @param title Plot title.
#' @param max_nodes Largest graph to lay out. Above it, part of the largest
#'   component is drawn, with a warning.
#'
#' @return A ggraph object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg)
#' pre <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' post <- nephila_example[nephila_example$sample_id == "patient_01_post", ]
#' d_pre <- map_repertoire_distribution(pre, rg)
#' d_post <- map_repertoire_distribution(post, rg)
#' lt <- longitudinal_transport(d_pre, d_post, cm, epsilon = 0.5)
#' \donttest{plot_transport(lt, ref_graph = rg)}
plot_transport <- function(transport_result,
                           ref_graph = NULL,
                           paga_graph = NULL,
                           membership = NULL,
                           top_flows = 20,
                           min_flow = NULL,
                           layout = "fr",
                           title = NULL,
                           max_nodes = 5000) {
  if (!inherits(transport_result, "immNephila_transport")) {
    stop("`transport_result` must be from longitudinal_transport().",
         call. = FALSE)
  }

  plan <- transport_result$plan
  graph <- paga_graph %||% ref_graph
  if (is.null(graph)) {
    stop("Provide either ref_graph or paga_graph.", call. = FALSE)
  }

  # Extract top flows from the plan. A partial sort finds the top k without
  # ordering all n^2 entries. A sparse plan is searched over its stored
  # near-pair flows.
  if (inherits(plan, "immNephila_sparse_plan")) {
    flow <- plan$near@x
    k <- min(top_flows, length(flow))
    top <- utils::head(order(-flow), k)
    flow_df <- data.frame(from = plan$near_i[top], to = plan$near_j[top],
                          flow = flow[top])
  } else {
    rn <- rownames(plan) %||% as.character(seq_len(nrow(plan)))
    cn <- colnames(plan) %||% as.character(seq_len(ncol(plan)))
    k <- min(top_flows, length(plan))
    cut <- -sort(-as.vector(plan), partial = k)[k]
    top <- which(plan >= cut, arr.ind = TRUE)
    top <- top[order(-plan[top]), , drop = FALSE]
    top <- top[seq_len(min(k, nrow(top))), , drop = FALSE]
    flow_df <- data.frame(from = rn[top[, 1]], to = cn[top[, 2]],
                          flow = plan[top])
  }
  flow_df <- flow_df[flow_df$flow > 0, ]

  if (!is.null(min_flow)) {
    flow_df <- flow_df[flow_df$flow >= min_flow, ]
  }

  # Laying out a very large graph is slow and unreadable: keep the largest
  # component up to max_nodes, as plot_network() does
  n_graph <- igraph::vcount(graph)
  if (n_graph > max_nodes) {
    warning("Graph has ", n_graph, " nodes (> max_nodes = ", max_nodes,
            "). Plotting part of the largest component.", call. = FALSE)
    comp <- igraph::components(graph)
    keep <- which(comp$membership == which.max(comp$csize))
    if (length(keep) > max_nodes) keep <- keep[seq_len(max_nodes)]
    graph <- igraph::induced_subgraph(graph, keep)
  }

  # Create a graph with flow edges overlaid
  p <- ggraph::ggraph(graph, layout = layout) +
    ggraph::geom_edge_link(alpha = 0.1) +
    ggraph::geom_node_point(color = "steelblue", size = 3) +
    ggraph::theme_graph(base_family = "")

  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}


#' Plot a depth-sensitivity rarefaction curve
#'
#' Visualize the output of [depth_sensitivity()]: the optimal-transport
#' distance between a subsampled repertoire and its own full-depth
#' distribution, as a function of subsampling depth. Each point is one
#' rarefaction draw; the line traces the per-depth mean. A flat curve near
#' zero indicates depth-robust distances; a steep, slowly-converging curve
#' means depth is a confounder and rarefaction is warranted.
#'
#' @param ds A `data.frame` from [depth_sensitivity()] with columns `depth`,
#'   `rep`, and `distance`. If a `slope` attribute is present it is shown as a
#'   subtitle.
#' @param title Optional plot title.
#'
#' @return A ggplot object.
#' @export
#'
#' @examples
#' data(nephila_example)
#' rg <- build_reference_graph(nephila_example, threshold = 0.15,
#'                             filter_v = FALSE, verbose = FALSE)
#' cm <- compute_graph_distances(rg)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' ds <- depth_sensitivity(sub, rg, cm, reps = 3, count_col = "count",
#'                         epsilon = 0.1, seed = 1)
#' plot_depth_sensitivity(ds)
plot_depth_sensitivity <- function(ds, title = NULL) {
  if (!is.data.frame(ds)) {
    stop("`ds` must be a data.frame from depth_sensitivity().", call. = FALSE)
  }
  required <- c("depth", "rep", "distance")
  if (!all(required %in% names(ds))) {
    stop("`ds` must have columns: depth, rep, distance.", call. = FALSE)
  }

  p <- ggplot2::ggplot(ds, ggplot2::aes(x = .data$depth, y = .data$distance)) +
    ggplot2::geom_point(alpha = 0.4, color = "steelblue") +
    ggplot2::stat_summary(fun = mean, geom = "line",
                          color = "firebrick", linewidth = 1) +
    ggplot2::stat_summary(fun = mean, geom = "point",
                          color = "firebrick", size = 2) +
    ggplot2::labs(x = "Subsampled depth",
                  y = "OT distance to full-depth repertoire") +
    ggplot2::theme_minimal()

  slope <- attr(ds, "slope")
  if (!is.null(slope) && is.finite(slope)) {
    p <- p + ggplot2::labs(subtitle = sprintf("slope = %.2e per read", slope))
  }
  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}
