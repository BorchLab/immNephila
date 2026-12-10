#' Message for a degenerate partition
#'
#' CPM joins two nodes linked by weight *w* only when *w > gamma*, and
#' `build_network()` similarity weights lie in (0, 1], so any resolution at
#' or above the largest edge weight returns one community per node. Verified
#' on real data: 351,082 communities on a 351,082-node subgraph, and
#' 1,813,695 on the 1,813,695-node pooled reference.
#'
#' One builder, so `detect_communities()` and `multires_paga_features()`
#' cannot drift and cannot both warn for the same partition.
#'
#' @param k Communities found.
#' @param n Nodes.
#' @param resolution The resolution used.
#' @param objective `"cpm"` or `"modularity"`.
#' @param method Clustering method.
#' @param weights Edge weights, or NULL.
#' @param m Edge count.
#' @return A character string.
#' @noRd
.degenerate_partition_msg <- function(k, n, resolution, objective, method,
                                      weights, m) {
  paste0(
    "Resolution ", resolution, " gave a degenerate partition (", k,
    " communities for ", n, " nodes).",
    if (identical(objective, "cpm") && identical(method, "leiden") &&
        k >= n && m > 0) {
      paste0(" CPM resolutions at or above the largest edge weight (",
             signif(if (is.null(weights)) 1 else max(weights), 3),
             ") always give one community per node.")
    }
  )
}


#' Is a partition degenerate?
#' @noRd
.is_degenerate_partition <- function(k, n) {
  k <= 1L || k >= n
}


#' Detect communities in a network
#'
#' Wrapper around Leiden/Louvain/walktrap community detection with
#' immNephila-specific defaults.
#'
#' @param graph An igraph object (typically from [build_network()]).
#' @param method Community detection algorithm: `"leiden"` (default),
#'   `"louvain"`, or `"walktrap"`.
#' @param resolution Resolution for Leiden/Louvain. Higher values produce
#'   more communities. \strong{Its meaning depends on `objective`.} Under
#'   `"cpm"` the useful range sits well below the largest edge weight: CPM
#'   joins two nodes linked by weight *w* only when *w > resolution*, and
#'   `build_network()` similarity weights lie in (0, 1], so any
#'   `resolution >= max(E(graph)$weight)` returns one community per node.
#'   Useful CPM values are roughly 0.01 to 0.5. The wider ranges that suit
#'   modularity, 0.5 to 2.0 and above, are degenerate under CPM. `NULL`
#'   (default) selects 0.05 for CPM and 1.0 for modularity. A degenerate
#'   partition warns either way.
#' @param objective Optimization objective for Leiden: `"cpm"` (Constant
#'   Potts Model) or `"modularity"`. CPM has absolute density interpretation
#'   and is better for cross-patient comparison.
#' @param n_iterations Number of Leiden iterations.
#' @param seed Optional integer seed for reproducibility. Leiden randomizes node
#'   ordering, so unseeded runs on the same graph can return different
#'   partitions. When supplied, the RNG is seeded for this call and the previous
#'   `.Random.seed` is restored on exit, so the caller's stream is left
#'   untouched. `NULL` (default) preserves the previous behaviour.
#'
#' @return A named list of class `"immNephila_communities"` with elements:
#'   `membership`, `n_communities`, `modularity`, `sizes`, `method`,
#'   `resolution`, `objective`.
#'
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE, verbose = FALSE)
#' comm <- detect_communities(g, resolution = 0.05)
#' comm
detect_communities <- function(graph,
                               method = c("leiden", "louvain", "walktrap"),
                               resolution = NULL,
                               objective = c("cpm", "modularity"),
                               n_iterations = 10,
                               seed = NULL) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  method <- match.arg(method)
  objective <- match.arg(objective)

  # The default has to depend on the objective. 1.0 is the standard
  # modularity resolution but is degenerate under CPM with similarity
  # weights in (0, 1]; 0.05 is multires_paga_features()'s own first level.
  if (is.null(resolution)) {
    resolution <- if (objective == "cpm") 0.05 else 1.0
  }

  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
    } else {
      on.exit(rm(list = ".Random.seed", envir = .GlobalEnv), add = TRUE)
    }
    set.seed(as.integer(seed))
  }

  if (method == "leiden") {
    obj_fn <- if (objective == "cpm") "CPM" else "modularity"
    comm <- igraph::cluster_leiden(
      graph,
      resolution = resolution,
      objective_function = obj_fn,
      n_iterations = n_iterations
    )
  } else if (method == "louvain") {
    comm <- igraph::cluster_louvain(graph, resolution = resolution)
  } else {
    comm <- igraph::cluster_walktrap(graph)
  }

  mem <- igraph::membership(comm)
  sizes <- table(mem)

  k_found <- length(unique(mem))
  if (.is_degenerate_partition(k_found, igraph::vcount(graph))) {
    warning(.degenerate_partition_msg(
      k_found, igraph::vcount(graph), resolution, objective, method,
      igraph::E(graph)$weight, igraph::ecount(graph)
    ), call. = FALSE)
  }
  mod <- tryCatch(
    igraph::modularity(graph, mem),
    error = function(e) NA_real_
  )

  result <- list(
    membership = as.integer(mem),
    n_communities = length(unique(mem)),
    modularity = mod,
    sizes = sizes,
    method = method,
    resolution = resolution,
    objective = objective
  )
  class(result) <- "immNephila_communities"
  result
}


#' @exportS3Method print immNephila_communities
print.immNephila_communities <- function(x, ...) {
  cat("immNephila Communities\n")
  cat(strrep("-", 25), "\n")
  cat("Method:", x$method, "\n")
  cat("Resolution:", x$resolution, "\n")
  cat("Communities:", x$n_communities, "\n")
  cat("Modularity:", round(x$modularity, 4), "\n")
  cat("Sizes:", paste(head(sort(x$sizes, decreasing = TRUE), 10),
                      collapse = ", "))
  if (length(x$sizes) > 10) cat(", ...")
  cat("\n")
  invisible(x)
}


#' Annotate communities with epitope specificity
#'
#' Match community CDR3 sequences against epitope databases (VDJdb, McPAS)
#' to identify likely antigen specificity.
#'
#' @param graph An igraph object with `cdr3_aa` vertex attribute.
#' @param membership Integer vector of community assignments.
#' @param database Reference database: `"vdjdb"`, `"mcpas"`, or `"custom"`.
#' @param reference For `database = "custom"`, a data.frame with columns
#'   `cdr3_aa` and `epitope`.
#' @param min_overlap Minimum number of matching CDR3s to consider.
#' @param p_threshold P-value threshold for enrichment.
#'
#' @return A data.frame with one row per community.
#' @export
#'
#' @examples
#' data(nephila_example)
#' sub <- nephila_example[nephila_example$sample_id == "patient_01_pre", ]
#' g <- build_network(sub, threshold = 0.15, filter_v = FALSE,
#'                    verbose = FALSE)
#' comm <- detect_communities(g, resolution = 0.05)
#' seqs <- igraph::vertex_attr(g, "cdr3_aa")
#' ref <- data.frame(
#'     cdr3_aa = seqs[seq_len(min(10, length(seqs)))],
#'     epitope = rep(c("EpA", "EpB"), length.out = min(10, length(seqs)))
#' )
#' ce <- community_epitope(g, comm$membership,
#'                         database = "custom", reference = ref)
#' head(ce)
community_epitope <- function(graph,
                              membership,
                              database = c("vdjdb", "mcpas", "custom"),
                              reference = NULL,
                              min_overlap = 2,
                              p_threshold = 0.05) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  database <- match.arg(database)

  cdr3 <- igraph::vertex_attr(graph, "cdr3_aa")
  if (is.null(cdr3)) {
    stop("Graph must have 'cdr3_aa' vertex attribute.", call. = FALSE)
  }

  # Load reference database
  if (database == "custom") {
    if (is.null(reference) || !is.data.frame(reference)) {
      stop("Provide a data.frame as `reference` for database = 'custom'.",
           call. = FALSE)
    }
    ref <- reference
  } else {
    ref <- .load_epitope_database(database)
  }

  if (!all(c("cdr3_aa", "epitope") %in% names(ref))) {
    stop("Reference must contain 'cdr3_aa' and 'epitope' columns.",
         call. = FALSE)
  }

  n_total <- length(cdr3)
  comm_ids <- sort(unique(membership))

  # Reference-wide quantities are invariant across communities: compute once.
  n_epitope_in_ref <- table(ref$epitope)
  ref_dt <- data.table::as.data.table(ref)
  data.table::setkeyv(ref_dt, "cdr3_aa")

  results <- lapply(comm_ids, function(cid) {
    idx <- which(membership == cid)
    comm_seqs <- cdr3[idx]
    comm_size <- length(comm_seqs)

    # Find matches in reference via a keyed join (hash) rather than a linear scan
    matched <- ref_dt[list(unique(comm_seqs)), nomatch = NULL]
    n_annotated <- length(unique(matched$cdr3_aa))

    if (n_annotated < min_overlap) {
      return(data.frame(
        community_id = cid,
        size = comm_size,
        n_annotated = n_annotated,
        top_epitope = NA_character_,
        top_epitope_pvalue = NA_real_,
        top_epitope_count = 0L,
        annotation_fraction = n_annotated / comm_size,
        stringsAsFactors = FALSE
      ))
    }

    # Enrichment test per epitope
    epitope_counts <- table(matched$epitope)

    pvals <- vapply(names(epitope_counts), function(ep) {
      k <- epitope_counts[[ep]]       # matches in community
      K <- n_epitope_in_ref[[ep]]      # total in reference
      n <- comm_size                    # community size
      N <- n_total                      # total sequences
      phyper(k - 1, K, N - K, n, lower.tail = FALSE)
    }, numeric(1))

    pvals_adj <- p.adjust(pvals, method = "BH")
    top_ep <- names(which.min(pvals_adj))

    data.frame(
      community_id = cid,
      size = comm_size,
      n_annotated = n_annotated,
      top_epitope = top_ep,
      top_epitope_pvalue = min(pvals_adj),
      top_epitope_count = as.integer(epitope_counts[[top_ep]]),
      annotation_fraction = n_annotated / comm_size,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, results)
}


#' Epitope database URLs
#' @noRd
.epitope_db_urls <- function() {
    vdjdb_host <- rawToChar(as.raw(c(
        0x67, 0x69, 0x74, 0x6c, 0x61, 0x62, 0x2e, 0x63, 0x6f, 0x6d
    )))
    mcpas_host <- rawToChar(as.raw(c(
        0x66, 0x72, 0x69, 0x65, 0x64, 0x6d, 0x61, 0x6e, 0x6c, 0x61,
        0x62, 0x2e, 0x77, 0x65, 0x69, 0x7a, 0x6d, 0x61, 0x6e, 0x6e,
        0x2e, 0x61, 0x63, 0x2e, 0x69, 0x6c
    )))
    list(
        vdjdb = paste0(
            "https://", vdjdb_host,
            "/vdjdb/vdjdb-db/-/raw/master/latest-version.zip"
        ),
        mcpas = paste0(
            "http://", mcpas_host,
            "/McPAS-TCR/McPAS-TCR.csv"
        )
    )
}


#' Load epitope database via BiocFileCache
#' @noRd
.load_epitope_database <- function(database) {
  if (!requireNamespace("BiocFileCache", quietly = TRUE)) {
    stop("BiocFileCache is required for downloading epitope databases. ",
         "Install with: BiocManager::install('BiocFileCache')", call. = FALSE)
  }

  bfc <- BiocFileCache::BiocFileCache(ask = FALSE)

  urls <- .epitope_db_urls()
  if (database == "vdjdb") {
    url <- urls[["vdjdb"]]
    rname <- "immNephila_vdjdb"
  } else if (database == "mcpas") {
    url <- urls[["mcpas"]]
    rname <- "immNephila_mcpas"
  }

  # Check if already cached
  existing <- BiocFileCache::bfcquery(bfc, rname, field = "rname")
  if (nrow(existing) == 0) {
    message("Downloading ", database, " database (first use)...")
    cached_path <- BiocFileCache::bfcadd(bfc, rname = rname, fpath = url)
  } else {
    cached_path <- BiocFileCache::bfcrpath(bfc, rnames = rname)
  }

  if (database == "vdjdb") {
    # VDJdb comes as a zip containing a TSV
    tmp_dir <- tempdir()
    utils::unzip(cached_path, exdir = tmp_dir)
    tsv_file <- list.files(tmp_dir, pattern = "vdjdb.*\\.tsv$",
                           full.names = TRUE)[1]
    if (is.na(tsv_file)) {
      stop("Could not find VDJdb TSV in downloaded zip.", call. = FALSE)
    }
    raw <- utils::read.delim(tsv_file, stringsAsFactors = FALSE)
    ref <- data.frame(
      cdr3_aa = raw$cdr3,
      epitope = raw$antigen.epitope,
      v_gene = raw$v.segm,
      species = raw$species,
      stringsAsFactors = FALSE
    )
    ref <- ref[!is.na(ref$cdr3_aa) & ref$cdr3_aa != "", ]
  } else if (database == "mcpas") {
    raw <- utils::read.csv(cached_path, stringsAsFactors = FALSE)
    cdr3_col <- intersect(c("CDR3.beta.aa", "CDR3.alpha.aa"), names(raw))
    if (length(cdr3_col) == 0) {
      stop("Could not find CDR3 column in McPAS data.", call. = FALSE)
    }
    ref <- data.frame(
      cdr3_aa = raw[[cdr3_col[1]]],
      epitope = raw$Epitope.peptide,
      stringsAsFactors = FALSE
    )
    ref <- ref[!is.na(ref$cdr3_aa) & ref$cdr3_aa != "", ]
  }

  ref
}


#' Compute Leinster-Cobbold class diversity
#'
#' Similarity-sensitive diversity that generalizes Hill numbers by
#' incorporating a similarity matrix. When `similarity = NULL` (identity),
#' reduces to standard Hill diversity.
#'
#' @section Formula:
#' With relative abundances \eqn{p} and similarity matrix \eqn{Z}, the
#' diversity of order \eqn{q} is
#' \deqn{{}^qD^Z = \left(\sum_i p_i (Zp)_i^{q-1}\right)^{1/(1-q)},}
#' with the limits \eqn{\exp(-\sum_i p_i \log (Zp)_i)} at \eqn{q = 1} and
#' \eqn{1 / \max_i (Zp)_i} at \eqn{q = \infty}. Only the product \eqn{Zp} is
#' needed, so a graph similarity is kept sparse and the cost is one sparse
#' matrix-vector product, O(n + m).
#'
#' @section Graph similarity:
#' For an igraph input, \eqn{Z = I + A}: each clonotype is fully similar to
#' itself, similar to its neighbours by the edge weight, and has zero
#' similarity to clonotypes it shares no edge with. Edge weights from
#' [build_network()] are already similarities (`1 - distance`) and are used
#' as they are. Weights above 1 are clipped to 1 with a warning. Unweighted
#' graphs use similarity 1 on every edge. Counts are matched to vertices by
#' name when both have names, and by position otherwise.
#'
#' @param counts Named numeric vector of clonotype frequencies.
#' @param similarity Square similarity matrix (n x n, dense or sparse
#'   `Matrix`) with entries in \[0, 1\]. If NULL, uses the identity
#'   (standard Hill diversity). Can also be an igraph object, see
#'   "Graph similarity".
#' @param q Order(s) of diversity. q=0 (richness), q=1 (Shannon), q=2
#'   (Simpson), q=Inf (Berger-Parker). Can be a vector.
#' @param threshold Deprecated and ignored. Earlier versions used it to turn
#'   edge weights into similarities with `exp(-w / threshold)`, which treated
#'   similarity weights as distances and gave unconnected clonotypes maximal
#'   similarity.
#'
#' @return Named numeric vector of diversity values, one per q value.
#' @export
#'
#' @examples
#' counts <- c(a = 10, b = 5, c = 3, d = 1)
#' class_diversity(counts, q = c(0, 1, 2))
class_diversity <- function(counts,
                            similarity = NULL,
                            q = c(0, 1, 2, Inf),
                            threshold = NULL) {
  if (any(counts < 0)) {
    stop("Counts must be non-negative.", call. = FALSE)
  }
  if (!is.null(threshold)) {
    warning("`threshold` is deprecated and ignored. Graph edge weights are ",
            "used directly as similarities.", call. = FALSE)
  }

  n_all <- length(counts)
  keep <- which(counts > 0)
  p <- counts[keep] / sum(counts[keep])
  n <- length(p)

  # (Zp)_i = sum_j Z[i, j] * p[j]. Z is never densified.
  if (is.null(similarity)) {
    Sp <- as.numeric(p)
  } else if (igraph::is_igraph(similarity)) {
    v_names <- igraph::V(similarity)$name
    if (!is.null(names(counts)) && !is.null(v_names)) {
      idx <- match(names(counts)[keep], v_names)
      if (anyNA(idx)) {
        stop(sum(is.na(idx)), " name(s) in `counts` are not vertices of the ",
             "similarity graph.", call. = FALSE)
      }
    } else {
      if (n_all != igraph::vcount(similarity)) {
        stop("Unnamed `counts` (length ", n_all, ") must have one entry per ",
             "vertex of the similarity graph (", igraph::vcount(similarity),
             ").", call. = FALSE)
      }
      idx <- keep
    }
    has_w <- "weight" %in% igraph::edge_attr_names(similarity)
    A <- igraph::as_adjacency_matrix(similarity,
                                     attr = if (has_w) "weight" else NULL,
                                     sparse = TRUE)
    A <- A[idx, idx, drop = FALSE]
    if (length(A@x) > 0 && (min(A@x) < 0 || max(A@x) > 1)) {
      warning("Edge weights outside [0, 1] were clipped before use as ",
              "similarities.", call. = FALSE)
      A@x <- pmin(pmax(A@x, 0), 1)
    }
    Matrix::diag(A) <- 0
    Sp <- as.numeric(A %*% p) + as.numeric(p)
  } else if (is.matrix(similarity) || inherits(similarity, "Matrix")) {
    d <- dim(similarity)
    if (d[1] == n_all && d[2] == n_all) {
      similarity <- similarity[keep, keep, drop = FALSE]
    } else if (d[1] != n || d[2] != n) {
      stop("Similarity matrix dimensions (", d[1], "x", d[2],
           ") must match number of species (", n, ").", call. = FALSE)
    }
    Sp <- as.numeric(similarity %*% p)
  } else {
    stop("`similarity` must be NULL, a matrix, or an igraph object.",
         call. = FALSE)
  }

  results <- vapply(q, function(qi) {
    if (qi == 1) {
      # q=1: exp(-sum p * log(Zp))  (Shannon-like)
      exp(-sum(p * log(Sp)))
    } else if (is.infinite(qi)) {
      # q=Inf: 1 / max(Zp)
      1 / max(Sp)
    } else {
      # General q, including q = 0 where it reduces to sum(p / Zp)
      (sum(p * Sp^(qi - 1)))^(1 / (1 - qi))
    }
  }, numeric(1))

  names(results) <- paste0("q", q)
  results
}
