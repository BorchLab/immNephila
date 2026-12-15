#' Normalise a V or J gene name to a comparable form
#'
#' Repertoire sources do not agree on how to write a gene name. The immNephila
#' reference maps write IMGT style, `TRBV9-1`, while Adaptive immunoSeq
#' archives write zero-padded names, `TRBV02-01`, and many pipelines append an
#' allele, `TRBV20-1*01`. `build_network(filter_v = TRUE)` and
#' [map_repertoire_distribution()] both match on the gene string, so two
#' sources written in different styles match nothing at all and report that as
#' a result. Measured on a real projection: 0.0000 of a cohort mapped to a
#' pooled reference on raw names, and 0.0272 after normalising.
#'
#' @section What it does:
#' In order: upper-cases and trims; rewrites an Adaptive `TCRB` locus prefix
#' to IMGT's `TRB`, so `TCRBV20-01` becomes `TRBV20-01`; drops a trailing
#' allele suffix (`*01`) when `drop_allele` is TRUE; resolves an ambiguous
#' call per `ambiguous`; then strips leading zeros from every numeric field,
#' so `TRBV02-01` becomes `TRBV2-1`.
#'
#' The prefix rewrite fires only on `TCR` followed by a locus letter
#' (`A`, `B`, `G`, `D`) and a segment letter (`V`, `D`, `J`), so nothing else
#' beginning with those three characters is touched.
#'
#' Zero stripping is deliberately conservative. A zero that is not padding is
#' left alone, so `TRBV10-3` and `TRBV1-10` are unchanged, and `TRBV9` and
#' `TRBV9-1` are different genes that stay different. The function only
#' removes padding and alleles; it never merges two gene names.
#'
#' @section Ambiguous calls versus dual-locus names:
#' A slash means two different things. `TRBV06-02/06-03` is an ambiguous
#' call: the caller could not tell two genes apart. But `TRAV29/DV5` is a
#' single gene's IMGT name, one of five genes shared between the TRA and TRD
#' loci, along with `TRAV14/DV4`, `TRAV23/DV6`, `TRAV36/DV7` and
#' `TRAV38-2/DV8`. These are told apart by what follows the slash: a digit
#' means an ambiguous call, a letter means part of the name. Dual-locus names
#' are always returned whole, under every `ambiguous` setting.
#'
#' Adaptive writes the same ambiguity with a comma and the full name on each
#' side, `TCRBV12-03,TCRBV12-04`. A comma never appears inside a single gene
#' name, so it needs no exception and is treated as an ambiguous call under
#' every `ambiguous` setting. Under `"keep"` a comma tie stays comma-joined
#' with each side normalised.
#'
#' `ambiguous = "first"` keeps the first listed gene. That is a stated
#' convention, not a disambiguation. Use `"drop"` when the V gene carries the
#' inference and a wrong assignment would be worse than a missing one.
#'
#' @param x Character vector of gene names. `NA` is returned as `NA`.
#' @param drop_allele Drop a trailing allele suffix such as `*01`.
#'   Default TRUE.
#' @param ambiguous How to resolve an ambiguous call such as
#'   `TRBV06-02/06-03`: `"first"` (default) keeps the first gene, `"drop"`
#'   returns `NA`, `"keep"` normalises each call and rejoins them with `/`.
#'
#' @return A character vector the same length as `x`.
#'
#' @seealso [v_vocabulary_overlap()] to find out whether two sources need
#'   this before they are compared.
#'
#' @examples
#' # Three writings of the same four genes
#' imgt <- c("TRBV9-1", "TRBV2-1", "TRBV20-1", "TRBV10-3")
#' adaptive <- c("TRBV09-01", "TRBV02-01", "TRBV20-01*01", "TRBV10-03")
#' immunoseq <- c("TCRBV09-01", "TCRBV02-01", "TCRBV20-01*01", "TCRBV10-03")
#' identical(normalize_v_gene(imgt), normalize_v_gene(adaptive))
#' identical(normalize_v_gene(imgt), normalize_v_gene(immunoseq))
#'
#' # A zero that is not padding survives, and a dual-locus name stays whole
#' normalize_v_gene(c("TRBV10-3", "TRBV1-10", "TRAV29/DV5"))
#'
#' # An ambiguous call, three ways, in both punctuations
#' normalize_v_gene("TRBV06-02/06-03", ambiguous = "first")
#' normalize_v_gene("TRBV06-02/06-03", ambiguous = "drop")
#' normalize_v_gene("TRBV06-02/06-03", ambiguous = "keep")
#' normalize_v_gene("TCRBV12-03,TCRBV12-04", ambiguous = "first")
#' @export
normalize_v_gene <- function(x,
                             drop_allele = TRUE,
                             ambiguous = c("first", "drop", "keep")) {
  ambiguous <- match.arg(ambiguous)
  if (length(x) == 0) return(character(0))

  v <- toupper(trimws(as.character(x)))
  na <- is.na(v)

  # Adaptive writes the locus as TCRB where IMGT writes TRB, so TCRBV20-01 and
  # TRBV20-1 are the same gene spelled two ways and match nothing at all. Only
  # rewritten when a locus letter and a segment letter follow, so nothing else
  # beginning with TCR is touched.
  v <- sub("^TCR([ABGD])([VDJ])", "TR\\1\\2", v)

  # Split the allele off before any zero stripping. IMGT writes alleles
  # two-digit (*01), so the padding rule must not reach into them.
  allele <- sub("^[^*]*", "", v)
  allele[is.na(v)] <- NA_character_
  v <- sub("\\*[0-9]+$", "", v)

  # A comma is Adaptive's ambiguity separator and never appears inside a
  # single gene name, so a comma is an ambiguous call with no exception to
  # check for. A digit after a slash is the IMGT form of the same thing. A
  # letter after a slash is part of a dual-locus name (TRAV29/DV5) and must
  # survive untouched.
  amb <- (grepl("/[0-9]", v) | grepl(",", v, fixed = TRUE)) & !na
  v <- switch(
    ambiguous,
    first = ifelse(amb, sub("[/,].*$", "", v), v),
    drop  = ifelse(amb, NA_character_, v),
    keep  = v
  )

  # Strip leading zeros from each numeric field, leaving a zero that is not
  # padding alone: TRBV02-01 -> TRBV2-1, but TRBV10-3 and TRBV1-10 unchanged.
  v <- gsub("(?<![0-9])0+([0-9])", "\\1", v, perl = TRUE)

  # Reattach the allele verbatim when it was asked to be kept
  if (!drop_allele) {
    keep <- !is.na(v) & !is.na(allele) & nzchar(allele)
    v[keep] <- paste0(v[keep], allele[keep])
  }

  v[na] <- NA_character_
  v
}


#' Compare two V gene vocabularies
#'
#' How much two sources' gene names overlap, before and after
#' [normalize_v_gene()]. A raw overlap near zero with a normalised overlap
#' near one means the two sources are the same repertoire written two ways,
#' and matching them on raw names will return nothing.
#'
#' @param x,y Character vectors of gene names. Duplicates and `NA` are
#'   dropped.
#'
#' @return A one-row `data.frame` with `n_x`, `n_y` (distinct names on each
#'   side), `n_intersect`, `jaccard_raw`, `n_intersect_normalized`,
#'   `jaccard_normalized`, and `recoverable`, the number of additional names
#'   that match once normalised.
#'
#' @seealso [normalize_v_gene()]
#'
#' @examples
#' v_vocabulary_overlap(c("TRBV9-1", "TRBV2-1"), c("TRBV09-01", "TRBV02-01"))
#' @export
v_vocabulary_overlap <- function(x, y) {
  ux <- unique(x[!is.na(x)])
  uy <- unique(y[!is.na(y)])
  nx <- normalize_v_gene(ux)
  ny <- normalize_v_gene(uy)
  nx <- unique(nx[!is.na(nx)])
  ny <- unique(ny[!is.na(ny)])

  jac <- function(a, b) {
    u <- length(union(a, b))
    if (u == 0) return(NA_real_)
    length(intersect(a, b)) / u
  }

  n_raw  <- length(intersect(ux, uy))
  n_norm <- length(intersect(nx, ny))

  data.frame(
    n_x = length(ux),
    n_y = length(uy),
    n_intersect = n_raw,
    jaccard_raw = jac(ux, uy),
    n_intersect_normalized = n_norm,
    jaccard_normalized = jac(nx, ny),
    recoverable = n_norm - n_raw,
    stringsAsFactors = FALSE
  )
}


#' Warn when two V vocabularies barely intersect
#'
#' The failure this catches is a silent 0.0: two sources whose gene names are
#' written differently match nothing, and nothing in the result says so. A
#' warning plus the name of the argument that fixes it is the whole remedy.
#'
#' @param query,reference Gene name vectors.
#' @param min_jaccard Warn below this raw Jaccard. Default 0.1.
#' @param what Noun for the message.
#' @return `invisible(NULL)`.
#' @noRd
.check_v_vocabulary <- function(query, reference, min_jaccard = 0.1,
                                what = "V gene", normalized = FALSE) {
  q <- unique(query[!is.na(query)])
  r <- unique(reference[!is.na(reference)])
  if (!length(q) || !length(r)) return(invisible(NULL))

  ov <- v_vocabulary_overlap(q, r)

  # When the caller has already asked for normalisation, the only thing worth
  # warning about is a gap normalisation does NOT close. Warning on the raw
  # overlap there would tell them to pass the argument they just passed.
  if (isTRUE(normalized)) {
    if (is.na(ov$jaccard_normalized) ||
        ov$jaccard_normalized >= min_jaccard) {
      return(invisible(NULL))
    }
    warning(
      what, " vocabularies still barely intersect after normalisation ",
      "(Jaccard ", signif(ov$jaccard_normalized, 3), "). Query has ",
      paste(utils::head(setdiff(q, r), 3), collapse = ", "),
      "; reference has ",
      paste(utils::head(setdiff(r, q), 3), collapse = ", "),
      ". These are not the same naming scheme, so `normalize_v = TRUE` ",
      "cannot bridge them. Check the locus and the species, or set ",
      "`v_col = NULL` to match on sequence alone.",
      call. = FALSE
    )
    return(invisible(NULL))
  }

  if (is.na(ov$jaccard_raw) || ov$jaccard_raw >= min_jaccard) {
    return(invisible(NULL))
  }

  only_q <- utils::head(setdiff(q, r), 3)
  only_r <- utils::head(setdiff(r, q), 3)
  warning(
    what, " vocabularies barely intersect: ", ov$n_intersect, " name(s) in ",
    "common out of ", ov$n_x, " in the query and ", ov$n_y,
    " in the reference (Jaccard ", signif(ov$jaccard_raw, 3), "). ",
    "Query has ", paste(only_q, collapse = ", "),
    "; reference has ", paste(only_r, collapse = ", "), ". ",
    if (ov$recoverable > 0) {
      paste0("normalize_v_gene() would match ", ov$recoverable,
             " more name(s); pass `normalize_v = TRUE`. ")
    },
    "Matching on the gene string as written will return almost nothing.",
    call. = FALSE
  )
  invisible(NULL)
}


#' Check a stored reference graph against this version's conventions
#'
#' The `samples` vertex attribute written before 0.99.2 was keyed on the CDR3
#' alone, so every V-variant of a multi-V sequence carried the first variant's
#' donor set. On the pooled reference that was 11.78% of nodes, and every
#' cross-donor recurrence statistic read from `samples` was wrong. A stored
#' `.rds` carried no record of how it was built, so the only way to tell was
#' to re-derive the vertex set and compare. [build_reference_graph()] now
#' stamps the convention onto the object, and this reads it.
#'
#' Two checks run. The stamp is authoritative when present. When it is absent
#' the function falls back to a positive signature of the old bug: under
#' correct attribution the V-variants of a multi-V sequence would sometimes
#' differ in their donor sets, so finding them byte-identical throughout is
#' evidence of broadcasting rather than of attribution.
#'
#' @param ref_graph A reference graph, typically read from an `.rds`.
#' @param action `"warn"` (default) or `"error"` when the reference looks
#'   stale.
#'
#' @return Invisibly, TRUE when the reference carries a current stamp and
#'   FALSE when it does not.
#'
#' @examples
#' ref <- data.frame(
#'   cdr3_aa = c("CASSLGQAYF", "CASSLGQAYW"),
#'   v_gene = c("TRBV9-1", "TRBV2-1"),
#'   sample_id = "s1", count = 1
#' )
#' rg <- suppressWarnings(
#'   build_reference_graph(ref, threshold = 0.2, verbose = FALSE)
#' )
#' validate_reference_graph(rg)
#' @export
validate_reference_graph <- function(ref_graph, action = c("warn", "error")) {
  action <- match.arg(action)
  if (!igraph::is_igraph(ref_graph)) {
    stop("`ref_graph` must be an igraph object.", call. = FALSE)
  }
  report <- if (action == "error") {
    function(...) stop(..., call. = FALSE)
  } else {
    function(...) warning(..., call. = FALSE)
  }

  key <- igraph::graph_attr(ref_graph, "samples_key")
  has_samples <- !is.null(igraph::vertex_attr(ref_graph, "samples"))

  if (is.null(key)) {
    if (has_samples) {
      report("This reference graph carries no `samples_key` stamp, so it was ",
             "built before 0.99.4 and possibly before 0.99.2. The `samples` ",
             "vertex attribute written before 0.99.2 gave every V-variant of ",
             "a multi-V sequence the first variant's donor set; that was ",
             "11.78% of nodes on the pooled map, and any recurrence or ",
             "publicness statistic read from it was wrong. Rebuild the ",
             "reference, or ignore `samples`.")
    }
    return(invisible(FALSE))
  }

  # Positive detection, which works with or without the stamp: byte-identical
  # donor sets across every V-variant of every multi-V sequence.
  seqs <- igraph::vertex_attr(ref_graph, "cdr3_aa")
  vg <- igraph::vertex_attr(ref_graph, "v_gene")
  if (has_samples && !is.null(seqs) && !is.null(vg)) {
    multi <- unique(seqs[duplicated(seqs)])
    if (length(multi)) {
      smp <- igraph::vertex_attr(ref_graph, "samples")
      ident <- vapply(multi, function(sq) {
        i <- which(seqs == sq)
        length(unique(vapply(smp[i], function(z)
          paste(sort(unique(unlist(z))), collapse = "\u0001"),
          character(1)))) == 1L
      }, logical(1))
      if (all(ident)) {
        report(
          "Every one of the ", length(multi), " multi-V sequence(s) in this ",
          "reference has a byte-identical `samples` set across its ",
          "V-variants. Correct per-variant attribution would differ at least ",
          "sometimes, so this is the signature of the pre-0.99.2 ",
          "broadcasting bug. Rebuild the reference before reading `samples`."
        )
        return(invisible(FALSE))
      }
    }
  }
  invisible(TRUE)
}
