#' Size-weighted mean of (largest component in block) / (block size)
#'
#' On a graph built with `filter_v = TRUE` every edge is intra-block, so each
#' component lies inside one block and the global
#' `largest_component_fraction` is capped by the largest block's share of the
#' nodes. On the pooled reference that ceiling was 8.21%, which made a
#' benchmark gate demanding > 0.5 fail for all 150 parameter combinations on
#' structural grounds rather than on anything about the parameters.
#'
#' Needs no `induced_subgraph`: components already refine blocks whenever no
#' edge crosses one. Returns NA when the graph carries no block attribute or
#' when some edge does cross a block, because then the quantity is not
#' defined.
#'
#' A block of one node has a largest-component share of exactly 1 and nothing
#' to connect, so small blocks pull the statistic toward 1 whatever the
#' threshold does. `min_block` drops them from both terms. The ratio is over
#' the surviving nodes, not over all of them, so dropping a block removes it
#' from the question rather than scoring it zero.
#'
#' @param graph An igraph object.
#' @param comp The result of `igraph::components(graph)`.
#' @param min_block Blocks with fewer than this many nodes are dropped from
#'   both the numerator and the denominator. `1L` keeps every block and is
#'   identical to the unfiltered statistic.
#' @return A number in (0, 1], or NA_real_ when no block survives.
#' @noRd
.block_component_fraction <- function(graph, comp, min_block = 1L) {
  blk <- igraph::vertex_attr(graph, "block")
  if (is.null(blk)) blk <- igraph::vertex_attr(graph, "v_gene")
  if (is.null(blk)) return(NA_real_)
  n <- igraph::vcount(graph)
  if (n == 0) return(NA_real_)
  el <- igraph::as_edgelist(graph, names = FALSE)
  if (nrow(el) > 0 && !all(blk[el[, 1]] == blk[el[, 2]], na.rm = TRUE)) {
    return(NA_real_)
  }
  dt <- data.table::data.table(comp = comp$membership, blk = as.character(blk))
  per_comp <- dt[, list(size = .N, blk = blk[1]), by = "comp"]
  per_blk <- per_comp[, list(biggest = max(size), n_block = sum(size)),
                      by = "blk"]
  if (min_block > 1L) {
    per_blk <- per_blk[per_blk$n_block >= min_block, ]
    if (!nrow(per_blk)) return(NA_real_)
  }
  # sum(n_block) is n when nothing is dropped, because every node sits in one
  # component and every component in one block.
  sum(per_blk$biggest) / sum(per_blk$n_block)
}


#' The largest block's share of the nodes
#'
#' The combinatorial ceiling on `largest_component_fraction` for a blocked
#' graph: no component can be larger than the block it sits in.
#' @noRd
.largest_block_fraction <- function(graph) {
  blk <- igraph::vertex_attr(graph, "block")
  if (is.null(blk)) blk <- igraph::vertex_attr(graph, "v_gene")
  if (is.null(blk)) return(NA_real_)
  n <- igraph::vcount(graph)
  if (n == 0) return(NA_real_)
  max(tabulate(as.integer(factor(blk)))) / n
}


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
#' @param centrality_cutoff Maximum path length counted by betweenness and
#'   closeness. Exact betweenness costs O(nm), which is out of reach for
#'   large graphs. `NULL` (default) is exact for graphs of up to
#'   `getOption("immNephila.exact_centrality_nodes", 10000)` nodes and uses a
#'   cutoff of 2 above that, with a message. The cost grows with the number
#'   of nodes within the cutoff, so 3 hops can be ten times slower than 2 on
#'   densely clustered graphs. Pass `-1` to force the exact
#'   calculation or a positive number to set the cutoff. The cutoff used is
#'   returned as `centrality$cutoff` (`NA` when exact). Path length counts
#'   hops. Edge weights are similarities, not lengths, so betweenness and
#'   closeness ignore them.
#' @param min_block Smallest block counted by
#'   `block_largest_component_fraction`. A block of one node has a
#'   largest-component share of exactly 1 and nothing to connect, so on a
#'   graph with many tiny blocks the unfiltered statistic reads high for a
#'   reason that has nothing to do with the threshold. Blocks below
#'   `min_block` are dropped from both terms. `1L` (default) keeps every
#'   block and reproduces the unfiltered value exactly. Affects only that one
#'   column; `largest_block_fraction` is the combinatorial ceiling over all
#'   nodes and is left alone.
#'
#' @return A named list of class `"immNephila_summary"` with metric
#'   categories as elements.
#'
#'   Two fields in `basic` exist for blocked graphs, where
#'   `filter_v = TRUE` makes the graph a disjoint union of per-V blocks and no
#'   edge can cross a block. `largest_block_fraction` is the combinatorial
#'   ceiling on `largest_component_fraction`, because no component can be
#'   bigger than the block holding it; on the pooled reference that ceiling
#'   was 8.21%, so a gate demanding more than 0.5 could never be met whatever
#'   the threshold. `block_largest_component_fraction` is the size-weighted
#'   mean, over blocks, of each block's largest-component share, which is the
#'   connectivity question the global figure cannot answer. Set `min_block`
#'   to drop blocks too small to carry the question. Both are
#'   `NA_real_` when the graph carries no block attribute.
#'
#'   In `clustering`, `clustering_coefficient` is an alias of
#'   `global_transitivity`: both are
#'   `igraph::transitivity(graph, type = "global")`. The alias is deprecated
#'   and will be removed; read `global_transitivity`.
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
                              normalize_by_size = TRUE,
                              centrality_cutoff = NULL,
                              min_block = 1L) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  metrics <- match.arg(metrics, several.ok = TRUE)
  community_method <- match.arg(community_method)
  if (!is.numeric(min_block) || length(min_block) != 1 || is.na(min_block) ||
      min_block < 1) {
    stop("`min_block` must be a single number >= 1.", call. = FALSE)
  }
  min_block <- as.integer(min_block)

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
      largest_block_fraction = .largest_block_fraction(graph),
      block_largest_component_fraction =
        .block_component_fraction(graph, comp, min_block),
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
      # An alias of global_transitivity, kept because downstream code reads
      # it with `%||% NA_real_` and would silently get NA if it vanished.
      # Scheduled for removal; see the @return note.
      clustering_coefficient = igraph::transitivity(graph, type = "global")
    )
  }

  # Centrality metrics
  if ("centrality" %in% metrics) {
    cutoff <- .resolve_centrality_cutoff(centrality_cutoff, n)
    # Centrality here is topological: path length counts hops, so the cutoff
    # means the same thing on weighted and unweighted graphs.
    btwn <- igraph::betweenness(graph, normalized = TRUE, weights = NA,
                                cutoff = cutoff)
    cls <- suppressWarnings(
      igraph::closeness(graph, normalized = TRUE, weights = NA,
                        cutoff = cutoff)
    )
    pr <- igraph::page_rank(graph)$vector

    result$centrality <- list(
      mean_betweenness = mean(btwn),
      mean_closeness = mean(cls, na.rm = TRUE),
      mean_pagerank = mean(pr),
      pagerank_entropy = shannon_entropy(pr),
      betweenness_centralization = max(btwn) - mean(btwn),
      cutoff = if (cutoff < 0) NA_real_ else cutoff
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


#' @exportS3Method print immNephila_summary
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


#' Choose the path-length cutoff for betweenness and closeness
#'
#' @param cutoff User value: NULL (automatic), negative (exact) or positive.
#' @param n Number of nodes.
#' @return The value to pass to igraph's `cutoff`: -1 for exact.
#' @noRd
.resolve_centrality_cutoff <- function(cutoff, n) {
  if (is.null(cutoff)) {
    limit <- getOption("immNephila.exact_centrality_nodes", 10000)
    if (n <= limit) return(-1)
    message("Graph has ", format(n, big.mark = ","), " nodes. Betweenness ",
            "and closeness use paths of at most 2 hops ",
            "(`centrality_cutoff = 2`). Pass `centrality_cutoff = -1` for ",
            "the exact O(nm) calculation.")
    return(2)
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || is.na(cutoff) ||
      cutoff == 0) {
    stop("`centrality_cutoff` must be NULL, -1 (exact) or a positive number.",
         call. = FALSE)
  }
  if (cutoff < 0) -1 else cutoff
}


#' Compare topological features between networks
#'
#' @param ... igraph objects to compare.
#' @param graphs Alternatively, a named list of igraph objects.
#' @param metrics Character vector of metric categories.
#' @param community_method,resolution,centrality_cutoff,min_block Passed to
#'   [summarize_network()] for every graph.
#' @param test,n_perm Not implemented. A list of networks without group
#'   labels defines no null hypothesis, so there is nothing to permute.
#'   `test = "permutation"` is an error. Both arguments will be removed.
#'
#' @return A data.frame with one row per network and columns for each metric.
#'   No test statistic or p-value is computed.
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
                             community_method = c("leiden", "louvain",
                                                   "walktrap"),
                             resolution = 1.0,
                             centrality_cutoff = NULL,
                             min_block = 1L,
                             test = c("none", "permutation"),
                             n_perm = NULL) {
  test <- match.arg(test)
  if (test == "permutation" || !is.null(n_perm)) {
    stop("Permutation testing is not implemented in compare_networks(). ",
         "The function returns descriptive metrics only. Run a label ",
         "permutation on the returned data.frame with your own group ",
         "labels.", call. = FALSE)
  }
  community_method <- match.arg(community_method)

  if (is.null(graphs)) {
    graphs <- list(...)
    if (is.null(names(graphs))) {
      names(graphs) <- paste0("network_", seq_along(graphs))
    }
  }

  if (length(graphs) < 2) {
    stop("At least two networks are required for comparison.", call. = FALSE)
  }

  summaries <- lapply(graphs, summarize_network, metrics = metrics,
                      community_method = community_method,
                      resolution = resolution,
                      centrality_cutoff = centrality_cutoff,
                      min_block = min_block)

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
#' @param centrality_cutoff Maximum path length (in hops) counted by
#'   betweenness. See [summarize_network()]. The cutoff used is stored in
#'   `attr(result, "centrality_cutoff")` (`NA` when exact).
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
                        return_subgraph = FALSE,
                        centrality_cutoff = NULL) {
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

  cutoff <- .resolve_centrality_cutoff(centrality_cutoff,
                                       igraph::vcount(graph))
  btwn <- igraph::betweenness(graph, normalized = TRUE, weights = NA,
                              cutoff = cutoff)
  pr <- igraph::page_rank(graph)$vector

  v_names <- igraph::V(graph)$name
  if (is.null(v_names)) v_names <- as.character(seq_along(deg))
  df <- data.frame(
    name = v_names[hub_idx],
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

  attr(df, "centrality_cutoff") <- if (cutoff < 0) NA_real_ else cutoff

  if (return_subgraph) {
    sg <- igraph::induced_subgraph(graph, hub_idx)
    attr(df, "subgraph") <- sg
  }

  df
}
