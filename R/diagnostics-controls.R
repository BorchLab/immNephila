# ==============================================================================
# Controls
# ==============================================================================
# Whether a repertoire-network result is real. Each function here pairs a
# measurement with the thing it has to beat, and in the immNephila analyses each
# of them overturned a result that looked solid without it:
#
#   cluster_purity()        has a 1/m floor, so a RANDOM pairing scores 0.5103
#                           and beats tcrdist3's published 0.44
#   purity_loo()            the out-of-sample version, where the same random
#                           pairing scores 0.0207
#   size_regression()       48 of 52 network features are graph-size proxies,
#                           median |rho| 0.98 against log10(n_nodes)
#   family_null()           a best-of-52 AUROC near 0.79 is what chance gives
#                           at 33 donors, so every prediction claim died here
#   constant_cost_control() an EDGELESS graph reproduces the graph transport at
#                           Pearson 0.9812, so the graph added almost nothing
#   epsilon_audit()         the default epsilon sits nearer the MMD limit than
#                           the transport limit, so it changes what is computed
#   noise_floor()           two constructions biased in opposite directions; an
#                           observation between them is not resolvable
# ==============================================================================

#' In-sample cluster purity, and its floor
#'
#' The share of clustered nodes carrying their own cluster's majority label.
#' Singleton clusters are excluded, since a cluster of one is pure by
#' definition and including them measures the clustering's shyness rather than
#' its quality.
#'
#' @section The floor, which is why this is a control and not a score:
#' For a cluster of size m the majority label is carried by at least
#' \eqn{\lceil m/2 \rceil} nodes whenever there are two labels, so purity
#' cannot fall below roughly \eqn{1/2}, and for a cluster of size 2 it cannot
#' fall below exactly \eqn{1/2}. A clustering that pairs nodes at random
#' therefore scores about 0.51, not 0. Measured on the immNephila VDJdb
#' benchmark: a random pairing at target size 2 gives 0.5096 against a floor of
#' 0.5000, and a random pairing overall gives 0.5103.
#'
#' Three published reference points, clusTCR at 0.09, GLIPH2 at 0.22 and
#' tcrdist3 at 0.44, all sit below that. They are not comparable to each other
#' or to anything else without the cluster-size distribution beside them, which
#' is why this function returns `max_cluster` and `median_cluster` next to
#' `purity` rather than purity alone.
#'
#' Use [purity_loo()] for a number without this floor.
#'
#' @param labels Ground-truth labels, any type coercible by `as.character`.
#' @param membership Cluster assignment, same length as `labels`.
#' @return A one-row data.table: n, n_clustered, retention, purity, n_clusters,
#'   max_cluster, median_cluster, n_labels_covered.
#' @seealso [purity_loo()]
#' @examples
#' set.seed(1)
#' lab <- rep(c("a", "b"), each = 50)
#' # a random pairing scores about 0.5, not 0
#' cluster_purity(lab, membership = sample(rep(seq_len(50), 2)))$purity
#' @export
cluster_purity <- function(labels, membership) {
  if (length(labels) != length(membership)) {
    stop("labels and membership must be the same length: ", length(labels),
         " and ", length(membership), ".", call. = FALSE)
  }
  dt <- data.table::data.table(lab = as.character(labels), cl = membership)
  sz <- dt[, list(N = .N), by = "cl"]
  big <- sz$cl[sz$N >= 2L]
  cl <- dt[dt$cl %in% big, ]
  n_clustered <- nrow(cl)
  if (!n_clustered) {
    return(data.table::data.table(
      n = nrow(dt), n_clustered = 0L, retention = 0, purity = NA_real_,
      n_clusters = 0L, max_cluster = 0L, median_cluster = NA_real_,
      n_labels_covered = 0L))
  }
  per <- cl[, list(N = .N), by = c("cl", "lab")][
    , list(m = sum(N), top = max(N)), by = "cl"]
  data.table::data.table(
    n = nrow(dt),
    n_clustered = n_clustered,
    retention = n_clustered / nrow(dt),
    purity = sum(per$top) / sum(per$m),
    n_clusters = nrow(per),
    max_cluster = max(per$m),
    median_cluster = as.numeric(stats::median(per$m)),
    n_labels_covered = data.table::uniqueN(cl$lab))
}

# Neighbour-label histogram as one tabulate() over a packed (node, label) key.
# The permutation null calls this B times, so it is written to avoid a per-node
# apply over the graph.
neighbour_purity_int <- function(lab_int, from, to, n, K) {
  node <- c(from, to)
  nlab <- c(lab_int[to], lab_int[from])
  tb <- tabulate((node - 1L) * K + nlab, nbins = n * K)
  M <- matrix(tb, nrow = K)
  deg <- .colSums(M, K, n)
  keep <- which(deg > 0L)
  if (!length(keep)) return(list(purity = NA_real_, n_nodes = 0L))
  Mk <- M[, keep, drop = FALSE]
  top <- apply(Mk, 2L, max)
  nties <- .colSums(Mk == rep(top, each = K), K, length(keep))
  own <- Mk[cbind(lab_int[keep], seq_along(keep))]
  credit <- ifelse(own == top, 1 / nties, 0)
  list(purity = mean(credit), n_nodes = length(keep))
}

#' Out-of-sample neighbour purity against a permutation null
#'
#' A node is scored by whether its own label is the majority among its graph
#' neighbours, with the node itself excluded. Ties split the credit. Because the
#' node never votes for itself, there is no 1/m floor: a random graph scores
#' near the label marginal rather than near 1/2. On the immNephila VDJdb
#' benchmark a random pairing gives 0.0207 here against 0.5103 from
#' [cluster_purity()], and the true labelling gives exactly 1.0.
#'
#' @section Why the null is a permutation and not an analytic marginal:
#' The scored set is the nodes of non-zero degree, which is degree-selected and
#' therefore enriched for the larger label groups. The share a random neighbour
#' would carry, computed from the label sizes, is not the right baseline for
#' that set. Measured on a VDJdb subsample: shuffling labels on the same graph
#' gives 0.730 where the analytic marginal predicts 1.000, a 27% bias. The
#' permutation holds the graph fixed and shuffles the labels, so it carries no
#' such bias.
#'
#' @param labels Ground-truth labels, length n.
#' @param from,to Integer edge endpoints, indexing into `labels`. Each edge is
#'   counted in both directions internally, so pass each edge once.
#' @param n Node count. Defaults to `length(labels)`.
#' @param B Permutations. Default 200.
#' @param seed Integer seed for the random draws, or `NULL` to use
#'   the ambient stream. When supplied, the RNG is seeded for this call
#'   only and the caller's `.Random.seed` is restored on exit.
#' @return A one-row data.table: purity, purity_null, purity_enrichment,
#'   p_purity, n_scored, n_edges, retention.
#' @seealso [cluster_purity()]
#' @examples
#' set.seed(1)
#' # A graph whose edges respect the labels perfectly: purity is 1 by
#' # construction, and the permutation null says what chance would give.
#' labels <- rep(c("A", "B"), each = 10)
#' from <- c(1:9, 11:19)
#' to <- c(2:10, 12:20)
#' purity_loo(labels, from, to, B = 20)
#' # retention matters as much as purity: it is the share of nodes that had a
#' # neighbour to score against at all.
#' @export
purity_loo <- function(labels, from, to, n = length(labels), B = 200L,
                       seed = 42L) {
  from <- as.integer(from)
  to <- as.integer(to)
  if (length(from) != length(to)) {
    stop("from and to must be the same length: ", length(from), " and ",
         length(to), ".", call. = FALSE)
  }
  lab <- as.character(labels)
  if (length(lab) != n) {
    stop("labels has length ", length(lab), " but n is ", n, ".", call. = FALSE)
  }
  if (length(from) && (max(c(from, to)) > n || min(c(from, to)) < 1L)) {
    stop("from and to must index into 1:", n, ".", call. = FALSE)
  }
  lev <- sort(unique(lab))
  K <- length(lev)
  li <- match(lab, lev)
  if (!length(from)) {
    return(data.table::data.table(
      purity = NA_real_, purity_null = NA_real_, purity_enrichment = NA_real_,
      p_purity = NA_real_, n_scored = 0L, n_edges = 0L, retention = 0))
  }
  np <- neighbour_purity_int(li, from, to, n, K)
  .seed_locally(seed)
  draws <- vapply(seq_len(B), function(i)
    neighbour_purity_int(li[sample.int(n)], from, to, n, K)$purity,
    numeric(1))
  draws <- draws[is.finite(draws)]
  nmu <- if (length(draws)) mean(draws) else NA_real_
  data.table::data.table(
    purity = np$purity,
    purity_null = nmu,
    purity_enrichment = if (is.finite(nmu) && nmu > 0) np$purity / nmu else NA_real_,
    p_purity = if (length(draws)) (1 + sum(draws >= np$purity)) / (1 + length(draws)) else NA_real_,
    n_scored = np$n_nodes,
    n_edges = length(from),
    retention = np$n_nodes / n)
}

#' How much of a feature is graph size
#'
#' Regresses each feature on \eqn{\log_{10}(\mathrm{size} + 1)} and returns the
#' R-squared, the slope, the Spearman correlation and the residual spread. A
#' high R-squared means the feature is largely a size proxy, so a curve drawn
#' against sampling depth is measuring how many sequences were kept rather than
#' anything about the repertoire.
#'
#' Measured on the immNephila subsampling ladder: 48 of 52 network features are
#' size proxies at median \eqn{|\rho| = 0.98}, leaving three independent
#' survivors. Running this before interpreting any per-sample network feature is
#' the cheapest control in the package.
#'
#' @param features Numeric matrix or data.frame, one row per observation and one
#'   column per feature.
#' @param size Numeric vector of graph sizes, length `nrow(features)`. Typically
#'   the node count.
#' @param min_obs Minimum complete observations a feature needs. Default 10.
#' @return A data.table with one row per feature: feature, r_squared, slope,
#'   spearman, n_obs, residual_sd, sd_value.
#' @seealso [family_null()]
#' @examples
#' set.seed(1)
#' size <- round(seq(100, 2000, length.out = 30))
#' features <- data.frame(
#'   # a feature that is really just the graph's size
#'   n_edges = size * 3 + rnorm(30, sd = 5),
#'   # and one that is not
#'   density = runif(30, 0.1, 0.2)
#' )
#' size_regression(features, size)
#' # n_edges is a size proxy by construction and shows it: spearman exactly 1
#' # and r_squared 0.88, against 0.01 for density. A feature that tracks size
#' # this closely carries no information beyond it, so drop it before any
#' # biological claim. Read spearman alongside r_squared, because a monotone
#' # but non-linear dependence on size shows up there first.
#' @export
size_regression <- function(features, size, min_obs = 10L) {
  features <- as.data.frame(features)
  if (nrow(features) != length(size)) {
    stop("features has ", nrow(features), " rows but size has length ",
         length(size), ".", call. = FALSE)
  }
  ls <- log10(as.numeric(size) + 1)
  out <- lapply(names(features), function(f) {
    v <- suppressWarnings(as.numeric(features[[f]]))
    ok <- is.finite(v) & is.finite(ls)
    if (sum(ok) < min_obs || !isTRUE(stats::sd(v[ok]) > 0)) {
      return(data.table::data.table(
        feature = f, r_squared = NA_real_, slope = NA_real_,
        spearman = NA_real_, n_obs = sum(ok), residual_sd = NA_real_,
        sd_value = if (sum(ok) > 1L) stats::sd(v[ok]) else NA_real_))
    }
    m <- stats::lm(v[ok] ~ ls[ok])
    data.table::data.table(
      feature = f,
      r_squared = summary(m)$r.squared,
      slope = unname(stats::coef(m)[2]),
      spearman = suppressWarnings(stats::cor(v[ok], ls[ok], method = "spearman")),
      n_obs = sum(ok),
      residual_sd = stats::sd(stats::residuals(m)),
      sd_value = stats::sd(v[ok]))
  })
  data.table::rbindlist(out, use.names = TRUE)[]
}

# Two-sided AUROC. max(a, 1 - a) because a feature that predicts the label
# backwards is just as much a finding as one that predicts it forwards, and the
# best-of null below has to be computed on the same statistic.
auroc_two_sided <- function(x, y) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]
  y <- as.logical(y[ok])
  n1 <- sum(y)
  n0 <- sum(!y)
  if (n1 < 2L || n0 < 2L || !isTRUE(stats::sd(x) > 0)) return(NA_real_)
  r <- rank(x)
  a <- (sum(r[y]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * n0)
  max(a, 1 - a)
}

#' Family-wise null for the best feature in a set
#'
#' Scanning m features for the one that best separates a label and then quoting
#' that feature's AUROC is a multiple-comparisons problem, and the usual
#' corrections are wrong here because repertoire features are strongly
#' correlated with each other. This function permutes the LABEL and leaves the
#' feature matrix untouched, so the correlation structure is preserved exactly
#' and the null is the distribution of the best-of-m statistic rather than of
#' one feature.
#'
#' This is the function that closed every prediction claim in the immNephila
#' analyses. On 33 donors with 9 responders and 53 network features, the best
#' observed AUROC was 0.699 against a null median of 0.704 and a 95th percentile
#' of 0.819, so p = 0.555. A best-of AUROC near 0.79 is what chance produces at
#' that sample size.
#'
#' @param features Numeric matrix or data.frame, one row per subject, one column
#'   per feature.
#' @param labels Logical or 0/1 vector, length `nrow(features)`.
#' @param B Permutations. Default 2000.
#' @param seed Integer seed for the random draws, or `NULL` to use
#'   the ambient stream. When supplied, the RNG is seeded for this call
#'   only and the caller's `.Random.seed` is restored on exit.
#' @return A list with
#'   \describe{
#'     \item{summary}{one row: n, n_pos, n_features, obs_best, obs_median,
#'       null_median, null_q95, p_best, clears}
#'     \item{per_feature}{feature and its observed two-sided AUROC}
#'     \item{null_max}{the B best-of draws, for plotting}
#'   }
#' @section The statistic:
#' AUROC is two-sided, `max(a, 1 - a)`, because a feature that separates the
#' label backwards is as much a claim as one that separates it forwards. The
#' null is computed on the same statistic.
#' @seealso [size_regression()]
#' @examples
#' set.seed(1)
#' labels <- rep(c(0, 1), each = 15)
#' features <- data.frame(
#'   # noise only: nothing here separates the labels
#'   f1 = rnorm(30), f2 = rnorm(30), f3 = rnorm(30),
#'   f4 = rnorm(30), f5 = rnorm(30)
#' )
#' # B is small here to keep the example quick; use the default for real work.
#' fn <- family_null(features, labels, B = 100)
#' fn$summary
#' # Read auroc_best against null_q95, not against 0.5. The best of five noise
#' # features beats 0.5 comfortably, which is the whole point of the null.
#' @export
family_null <- function(features, labels, B = 2000L, seed = 42L) {
  M <- as.matrix(as.data.frame(features))
  if (nrow(M) != length(labels)) {
    stop("features has ", nrow(M), " rows but labels has length ",
         length(labels), ".", call. = FALSE)
  }
  y <- as.logical(labels)
  if (anyNA(y)) stop("labels must not contain NA.", call. = FALSE)
  if (sum(y) < 2L || sum(!y) < 2L) {
    stop("labels needs at least 2 in each class, has ", sum(y), " and ",
         sum(!y), ".", call. = FALSE)
  }
  obs <- apply(M, 2, auroc_two_sided, y = y)
  if (all(is.na(obs))) stop("no feature yielded a usable AUROC.", call. = FALSE)
  .seed_locally(seed)
  null_max <- vapply(seq_len(B), function(i) {
    yp <- sample(y)
    suppressWarnings(max(apply(M, 2, auroc_two_sided, y = yp), na.rm = TRUE))
  }, numeric(1))
  null_max <- null_max[is.finite(null_max)]
  ob <- max(obs, na.rm = TRUE)
  q95 <- unname(stats::quantile(null_max, 0.95))
  list(
    summary = data.table::data.table(
      n = nrow(M), n_pos = sum(y), n_features = ncol(M),
      obs_best = ob, obs_median = stats::median(obs, na.rm = TRUE),
      null_median = stats::median(null_max), null_q95 = q95,
      p_best = mean(null_max >= ob), clears = ob > q95),
    per_feature = data.table::data.table(
      feature = colnames(M), auroc = unname(obs))[order(-auroc)],
    null_max = null_max)
}

#' What the graph contributes, against an edgeless graph
#'
#' An edgeless graph on the same nodes, truncated at the same radius, IS a
#' constant cost: every off-diagonal pair sits at exactly `max_dist` and the
#' diagonal is zero. Running both costs through the same solver at the same
#' epsilon separates what the graph's geometry contributes from what the
#' entropic regulariser contributes, which a comparison against exact total
#' variation cannot do.
#'
#' The constant arm also checks the solver. On a constant cost c the exact
#' Wasserstein distance is
#'
#' \deqn{W_c(a, b) = c \cdot TV(a, b) = \tfrac{c}{2} \|a - b\|_1,}
#'
#' so `const_vs_rTV_ratio` should be 1. A value away from 1 means the solver is
#' not returning a transport distance at this epsilon, which is a different
#' problem from the graph being uninformative, and [epsilon_audit()] is what
#' separates them.
#'
#' Measured on Frischholz2026 at theta 0.10: the graph and the edgeless control
#' correlate at Pearson 0.9812, so the graph supplies almost nothing at the
#' operating point the pipeline used.
#'
#' @param P Numeric matrix of distributions, one row per sample, one column per
#'   coordinate. Rows are normalised internally.
#' @param graph An igraph object on `ncol(P)` vertices.
#' @param epsilon Entropic regularisation, passed to [repertoire_wasserstein()].
#' @param max_dist Truncation radius. Default: the graph's weighted diameter on
#'   its largest component, rounded up.
#' @param sparse Passed to [compute_graph_distances()]. Default `TRUE`, which is
#'   the only tractable choice above a few thousand coordinates.
#' @param ... Passed to [repertoire_wasserstein()].
#' @return A list with `summary` (one row of correlations and ratios) and the
#'   two pairwise distance vectors `d_graph` and `d_const`.
#' @section Reading it:
#' A high `graph_vs_const_pearson` means the graph is not doing the work. The
#' number to quote is that correlation, not the transport distances themselves.
#' @section The self-check needs a small epsilon, which is hard to converge:
#' `const_vs_rTV_ratio` only equals 1 near the transport limit, so checking the
#' solver means asking it for the regime it finds hardest. At epsilon small
#' enough for the check to be meaningful, Sinkhorn commonly hits its iteration
#' cap and warns, with a marginal error around 1e-4 that does not affect the
#' ratio. Pass a larger `max_iter` through `...` to silence it. Treat a warning
#' here as a note about the solver's budget, not about the control.
#'
#' On Frischholz2026 at theta 0.10 and epsilon 0.45 the ratio is 0.758, not 1,
#' which says the solver is not returning a transport distance even on a
#' constant cost at the epsilon the pipeline used. That is a separate problem
#' from the graph being uninformative, and [epsilon_audit()] is what tells them
#' apart.
#' @seealso [epsilon_audit()], [repertoire_wasserstein()]
#' @examples
#' set.seed(1)
#' # A sparse graph, which is what a V-blocked repertoire map looks like.
#' g <- igraph::make_ring(40)
#' igraph::E(g)$weight <- 1
#' igraph::V(g)$name <- as.character(seq_len(40))
#' P <- matrix(rexp(5 * 40), nrow = 5)
#' P <- P / rowSums(P)
#'
#' cc <- constant_cost_control(P, g, epsilon = 0.5, max_dist = 5)
#' cc$summary$graph_vs_const_pearson
#' # 0.649 on this ring, which is well connected. The closer this gets to 1,
#' # the less the graph's geometry contributes: at 1 the distances would be
#' # unchanged with every edge deleted. On a V-blocked repertoire map it runs
#' # above 0.98. Quote this correlation, not the transport distances.
#' @export
constant_cost_control <- function(P, graph, epsilon, max_dist = NULL,
                                  sparse = TRUE, ...) {
  if (!inherits(graph, "igraph")) {
    stop("graph must be an igraph object.", call. = FALSE)
  }
  P <- as.matrix(P)
  n <- ncol(P)
  if (igraph::vcount(graph) != n) {
    stop("graph has ", igraph::vcount(graph), " vertices but P has ", n,
         " columns. They must match.", call. = FALSE)
  }
  P <- P / pmax(rowSums(P), .Machine$double.eps)
  if (is.null(max_dist)) {
    cp <- igraph::components(graph)
    lc <- igraph::induced_subgraph(
      graph, which(cp$membership == which.max(cp$csize)))
    w <- if (is.null(igraph::E(lc)$weight)) NULL else 1 / igraph::E(lc)$weight
    dd <- igraph::distances(lc, weights = w)
    fin <- dd[is.finite(dd)]
    max_dist <- if (length(fin)) ceiling(max(fin)) else 1
  }
  g0 <- igraph::make_empty_graph(n = n, directed = FALSE)
  Cg <- compute_graph_distances(graph, max_dist = max_dist, sparse = sparse)
  C0 <- compute_graph_distances(g0, max_dist = max_dist, sparse = sparse)

  iu <- which(upper.tri(matrix(0, nrow(P), nrow(P))), arr.ind = TRUE)
  pair_d <- function(C) {
    vapply(seq_len(nrow(iu)), function(k)
      repertoire_wasserstein(P[iu[k, 1], ], P[iu[k, 2], ], C,
                             epsilon = epsilon, ...)$distance,
      numeric(1))
  }
  # One warning for the whole sweep, not one per pair. See
  # .collect_nonconvergence(): this function solves every pair separately,
  # which is exactly the loop that collapsed into "50 or more warnings".
  cg <- .collect_nonconvergence(pair_d(Cg))
  cc <- .collect_nonconvergence(pair_d(C0))
  d_graph <- cg$value
  d_const <- cc$value
  tv <- vapply(seq_len(nrow(iu)), function(k)
    0.5 * sum(abs(P[iu[k, 1], ] - P[iu[k, 2], ])), numeric(1))

  list(
    summary = data.table::data.table(
      n_samples = nrow(P), n_pairs = nrow(iu), n_coords = n,
      max_dist = max_dist, epsilon = epsilon,
      n_not_converged_graph = cg$n_not_converged,
      n_not_converged_const = cc$n_not_converged,
      const_vs_rTV_spearman = suppressWarnings(
        stats::cor(d_const, max_dist * tv, method = "spearman")),
      const_vs_rTV_ratio = stats::median(d_const / (max_dist * tv)),
      graph_vs_const_spearman = suppressWarnings(
        stats::cor(d_graph, d_const, method = "spearman")),
      graph_vs_const_pearson = suppressWarnings(
        stats::cor(d_graph, d_const)),
      graph_vs_tv_spearman = suppressWarnings(
        stats::cor(d_graph, tv, method = "spearman")),
      median_graph = stats::median(d_graph),
      median_const = stats::median(d_const)),
    d_graph = d_graph, d_const = d_const, tv = tv)
}

#' Which regime epsilon puts the solver in
#'
#' Debiased Sinkhorn interpolates between two limits, and on a constant cost c
#' both have closed forms:
#'
#' \deqn{\varepsilon \to 0: \quad W_c(a,b) = c \cdot TV(a,b) = \tfrac{c}{2}\|a-b\|_1}
#' \deqn{\varepsilon \to \infty: \quad \mathrm{MMD}^2 \text{ with kernel } -C = c\,\|a-b\|_2^2}
#'
#' Those are different statistics, not the same statistic at different scales.
#' The first is a transport distance. The second is a maximum mean discrepancy
#' and it reorders pairs. This function runs the solver on a constant cost, the
#' only case where both limits are available in closed form, and reports the
#' rank correlation against each, so the epsilon in use can be placed.
#'
#' Measured on Frischholz2026: at the package default epsilon the result
#' correlates with the MMD limit at Spearman 0.8895 and with the transport limit
#' at 0.4355. The default sits in the MMD regime, so it changes what is
#' computed, not just its scale.
#'
#' @param P Numeric matrix of distributions, one row per sample. Rows are
#'   normalised internally.
#' @param epsilon Numeric vector of epsilons to audit.
#' @param max_dist The constant off-diagonal cost. Default 1.
#' @param sparse Passed to [compute_graph_distances()]. Default `TRUE`.
#' @param ... Passed to [repertoire_wasserstein()].
#' @return A data.table with one row per epsilon: epsilon, max_dist,
#'   rho_transport_limit, rho_mmd_limit, ratio_transport, regime.
#' @section regime:
#' `"transport"` when the transport correlation is the higher of the two,
#' `"mmd"` when the MMD correlation is, `"ambiguous"` when they are within 0.05.
#' Report it next to every transport number.
#' @seealso [constant_cost_control()], [repertoire_wasserstein()]
#' @examples
#' set.seed(1)
#' P <- matrix(rexp(6 * 30), nrow = 6)
#' P <- P / rowSums(P)
#'
#' epsilon_audit(P, epsilon = c(0.05, 0.5, 5))
#' # Read the `regime` column. A row labelled "mmd" is not a transport
#' # distance, whatever the function that produced it is called. Report the
#' # label next to the number.
#' @export
epsilon_audit <- function(P, epsilon, max_dist = 1, sparse = TRUE, ...) {
  P <- as.matrix(P)
  P <- P / pmax(rowSums(P), .Machine$double.eps)
  n <- ncol(P)
  g0 <- igraph::make_empty_graph(n = n, directed = FALSE)
  C0 <- compute_graph_distances(g0, max_dist = max_dist, sparse = sparse)
  iu <- which(upper.tri(matrix(0, nrow(P), nrow(P))), arr.ind = TRUE)
  tv <- vapply(seq_len(nrow(iu)), function(k)
    0.5 * sum(abs(P[iu[k, 1], ] - P[iu[k, 2], ])), numeric(1))
  l2s <- vapply(seq_len(nrow(iu)), function(k)
    sum((P[iu[k, 1], ] - P[iu[k, 2], ])^2), numeric(1))

  out <- lapply(epsilon, function(eps) {
    collected <- .collect_nonconvergence(
      vapply(seq_len(nrow(iu)), function(k)
        repertoire_wasserstein(P[iu[k, 1], ], P[iu[k, 2], ], C0,
                               epsilon = eps, ...)$distance, numeric(1))
    )
    d <- collected$value
    rt <- suppressWarnings(stats::cor(d, max_dist * tv, method = "spearman"))
    rm <- suppressWarnings(stats::cor(d, max_dist * l2s, method = "spearman"))
    data.table::data.table(
      epsilon = eps, max_dist = max_dist, n_pairs = nrow(iu),
      n_not_converged = collected$n_not_converged,
      rho_transport_limit = rt, rho_mmd_limit = rm,
      ratio_transport = stats::median(d / (max_dist * tv)),
      regime = if (!is.finite(rt) || !is.finite(rm)) NA_character_
               else if (abs(rt - rm) < 0.05) "ambiguous"
               else if (rt > rm) "transport" else "mmd")
  })
  data.table::rbindlist(out, use.names = TRUE)[]
}

#' Resampling noise floor, both constructions, with their bias directions
#'
#' How far apart two draws of ONE sample land. Any difference between two real
#' samples smaller than this is not resolvable. Two constructions are available
#' and they are biased in opposite directions, so both are returned and an
#' observation is interpretable only if it sits outside both.
#'
#' \describe{
#'   \item{split_half}{Two disjoint halves of one library. Every singleton
#'     template lands in exactly one half and can never be shared, so this
#'     OVERSTATES the distance. Biased apart.}
#'   \item{independent_draw}{Two independent draws from the whole library. They
#'     can take the same template twice, so this UNDERSTATES it. Biased
#'     together, and the bias grows as the library gets shallower, so it is not
#'     a constant offset across samples of different depth.}
#' }
#'
#' On Frischholz2026 the observation sat BETWEEN the two floors, which is why
#' that cohort's temporal question was unanswerable. On unsorted bulk it sat
#' above both.
#'
#' @param counts Numeric vector of template counts for one sample, one entry per
#'   clonotype.
#' @param depth Templates to draw per half. `split_half` needs
#'   `2 * depth <= sum(counts)`.
#' @param reps Draws per construction. Default 20.
#' @param dist_fun Optional. A function of two numeric vectors returning a
#'   distance. The vectors are per-clonotype counts for the two draws, in the
#'   coordinate system of `counts`. Default: one minus Jaccard on presence.
#' @param seed Integer seed for the random draws, or `NULL` to use
#'   the ambient stream. When supplied, the RNG is seeded for this call
#'   only and the caller's `.Random.seed` is restored on exit.
#' @return A data.table with one row per construction: floor, bias, mean_dist,
#'   sd_dist, reps, depth, n_clonotypes, total_templates, usable.
#' @seealso [rarefy_counts()]
#' @examples
#' set.seed(1)
#' noise_floor(rpois(500, 4) + 1, depth = 200, reps = 5)
#' @export
noise_floor <- function(counts, depth, reps = 20L, dist_fun = NULL,
                        seed = 42L) {
  counts <- as.numeric(counts)
  if (anyNA(counts) || any(counts < 0)) {
    stop("counts must be non-negative and complete.", call. = FALSE)
  }
  tot <- sum(counts)
  if (is.null(dist_fun)) {
    dist_fun <- function(a, b) {
      pa <- a > 0
      pb <- b > 0
      u <- sum(pa | pb)
      if (!u) return(NA_real_)
      1 - sum(pa & pb) / u
    }
  }
  usable <- tot >= 2 * depth
  idx <- rep.int(seq_along(counts), as.integer(round(counts)))
  as_vec <- function(ii) {
    # tabulate() already returns a zero-filled vector of this length, so
    # there is nothing to add it to.
    as.numeric(tabulate(ii, nbins = length(counts)))
  }
  .seed_locally(seed)
  sh <- rep(NA_real_, reps)
  id <- rep(NA_real_, reps)
  for (r in seq_len(reps)) {
    if (usable) {
      p <- sample(idx)
      sh[r] <- dist_fun(as_vec(p[seq_len(depth)]),
                        as_vec(p[depth + seq_len(depth)]))
    }
    if (tot >= depth) {
      id[r] <- dist_fun(as_vec(sample(idx, depth)),
                        as_vec(sample(idx, depth)))
    }
  }
  data.table::data.table(
    floor = c("split_half", "independent_draw"),
    bias = c("apart: every singleton template sits in one half only",
             "together: the two draws can take the same template"),
    mean_dist = c(mean(sh, na.rm = TRUE), mean(id, na.rm = TRUE)),
    sd_dist = c(stats::sd(sh, na.rm = TRUE), stats::sd(id, na.rm = TRUE)),
    reps = reps, depth = depth,
    n_clonotypes = length(counts), total_templates = tot,
    usable = c(usable, tot >= depth))
}
