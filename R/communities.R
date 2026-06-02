#' Detect communities in a network
#'
#' Wrapper around Leiden/Louvain/walktrap community detection with
#' immNephila-specific defaults.
#'
#' @param graph An igraph object (typically from [build_network()]).
#' @param method Community detection algorithm: `"leiden"` (default),
#'   `"louvain"`, or `"walktrap"`.
#' @param resolution Resolution parameter for Leiden/Louvain. Higher values
#'   produce more communities. Typical ranges for TCR networks: Level 1
#'   (0.01-0.1), Level 2 (0.5-2.0), Level 3 (5.0-20.0).
#' @param objective Optimization objective for Leiden: `"cpm"` (Constant
#'   Potts Model) or `"modularity"`. CPM has absolute density interpretation
#'   and is better for cross-patient comparison.
#' @param n_iterations Number of Leiden iterations.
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
#' comm <- detect_communities(g, resolution = 1.0)
#' comm
detect_communities <- function(graph,
                               method = c("leiden", "louvain", "walktrap"),
                               resolution = 1.0,
                               objective = c("cpm", "modularity"),
                               n_iterations = 10) {
  if (!igraph::is_igraph(graph)) {
    stop("`graph` must be an igraph object.", call. = FALSE)
  }
  method <- match.arg(method)
  objective <- match.arg(objective)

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


#' @export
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
#' comm <- detect_communities(g, resolution = 1.0)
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
#' @param counts Named numeric vector of clonotype frequencies.
#' @param similarity Square similarity matrix (n x n). If NULL, uses
#'   identity matrix (standard Hill diversity). Can also be an igraph
#'   object, from which similarity is extracted from edge weights.
#' @param q Order(s) of diversity. q=0 (richness), q=1 (Shannon), q=2
#'   (Simpson), q=Inf (Berger-Parker). Can be a vector.
#' @param threshold Decay parameter for converting distances to
#'   similarities.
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
                            threshold = 0.30) {
  if (any(counts < 0)) {
    stop("Counts must be non-negative.", call. = FALSE)
  }

  counts <- counts[counts > 0]
  n <- length(counts)
  p <- counts / sum(counts)

  # Build similarity matrix
  if (is.null(similarity)) {
    S <- diag(n)
  } else if (igraph::is_igraph(similarity)) {
    # Extract from graph edge weights
    adj <- as.matrix(igraph::as_adjacency_matrix(similarity, attr = "weight"))
    # Convert distances to similarity: S = exp(-d / threshold)
    S <- exp(-adj / threshold)
    diag(S) <- 1
  } else if (is.matrix(similarity)) {
    if (nrow(similarity) != n || ncol(similarity) != n) {
      stop("Similarity matrix dimensions (", nrow(similarity), "x",
           ncol(similarity), ") must match number of species (", n, ").",
           call. = FALSE)
    }
    S <- similarity
  } else {
    stop("`similarity` must be NULL, a matrix, or an igraph object.",
         call. = FALSE)
  }

  # Compute (Sp)_i = sum_j S[i,j] * p[j]
  Sp <- as.numeric(S %*% p)

  results <- vapply(q, function(qi) {
    if (qi == 0) {
      # q=0: number of species with Sp > 0
      sum(Sp > 0)
    } else if (qi == 1) {
      # q=1: exp(-sum p * log(Sp))  (Shannon-like)
      exp(-sum(p * log(Sp)))
    } else if (is.infinite(qi)) {
      # q=Inf: 1 / max(Sp)
      1 / max(Sp)
    } else {
      # General q: (sum p * Sp^(q-1))^(1/(1-q))
      (sum(p * Sp^(qi - 1)))^(1 / (1 - qi))
    }
  }, numeric(1))

  names(results) <- paste0("q", q)
  results
}
