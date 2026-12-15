# ==============================================================================
# Sharing diagnostics
# ==============================================================================
# How often a clonotype appears in more than one donor, and whether that number
# means anything. The second half is the part that is usually missing.
#
# Every statistic here is a function of an occurrence table alone. None of them
# needs a graph, a projection or a clustering, which is deliberate: a sharing
# number computed on a derived object inherits that object's size behaviour,
# and that is what makes most published publicness figures hard to read.
# ==============================================================================

#' Abundance strata for sharing comparisons
#'
#' A clonotype seen 200 times in one donor is more likely to be seen again in
#' another than one seen once, for sampling reasons that have nothing to do with
#' public recognition. Every comparison in this file is made within an abundance
#' stratum for that reason, and the default breaks are the ones the immNephila
#' analyses used.
#'
#' @param count Integer or numeric template counts.
#' @param breaks Cut points. Default `c(0, 1, 2, 5, 20, Inf)`.
#' @param labels Stratum labels. Default `c("1", "2", "3-5", "6-20", ">20")`.
#' @return A factor of the same length as `count`. A count of 0 returns `NA`,
#'   because the default breaks start at 0 and are right-closed, so 0 falls in
#'   no interval. That is deliberate: a clonotype with no observations has no
#'   size stratum. Filter zero counts out before stratifying, or pass
#'   `breaks = c(-1, 1, 2, 5, 20, Inf)` to place them with the singletons.
#' @examples
#' size_stratum(c(1, 2, 4, 11, 500))
#'
#' # A zero count has no stratum
#' size_stratum(c(0, 1, 5))
#' @export
size_stratum <- function(count,
                         breaks = c(0, 1, 2, 5, 20, Inf),
                         labels = c("1", "2", "3-5", "6-20", ">20")) {
  cut(count, breaks = breaks, labels = labels, right = TRUE)
}

# Exact distribution of a sum of independent Bernoulli(p_j) by convolution.
# The donor count is small, tens at most, so the dynamic program is trivial and
# there is no reason to approximate it.
poisbinom_pmf <- function(p) {
  p <- p[is.finite(p)]
  p <- pmin(pmax(p, 0), 1)
  f <- 1
  for (pj in p) f <- c(f * (1 - pj), 0) + c(0, f * pj)
  f
}

# P(K >= k) for k = 0 .. length(p). Index 1 is P(K >= 0) and equals 1.
poisbinom_tail <- function(p) {
  f <- poisbinom_pmf(p)
  rev(cumsum(rev(f)))
}

#' Cross-donor recurrence against an analytic expectation
#'
#' The recurrence spectrum is the share of clonotypes seen in at least k donors,
#' for k = 1 up to the donor count. On its own that curve says nothing, because
#' a clonotype's chance of reappearing depends on how abundant it is and on how
#' deeply each donor was sampled. This function pairs each observed value with
#' the value expected under independent occurrence within an abundance stratum.
#'
#' The expectation is exact rather than simulated. Within stratum s, donor j
#' carries \eqn{n_{js}} of the \eqn{D_s} clonotypes in that stratum, so under
#' independence a clonotype of that stratum appears in donor j with probability
#' \eqn{p_{js} = n_{js} / D_s}. The number of donors carrying it is then a sum
#' of independent Bernoulli variables with unequal probabilities, which is
#' Poisson-binomial, and
#'
#' \deqn{E[\#\{K \ge k\}] = \sum_s D_s \, P(\mathrm{PoisBin}(p_{\cdot s}) \ge k).}
#'
#' Donors carrying nothing of a stratum contribute \eqn{p = 0} and drop out.
#'
#' @param occ A data.frame or data.table with columns `donor`, `clone` and
#'   `count`. One row per (donor, clonotype). Duplicate rows are summed.
#' @param k_max Largest k to report. Defaults to the donor count.
#' @return A list with
#'   \describe{
#'     \item{spectrum}{k, n_obs, n_exp, r_obs, r_exp, enrichment}
#'     \item{strata}{per-stratum clonotype counts and sharing}
#'     \item{clones}{per-clonotype max count, stratum and donor count K}
#'     \item{n_donors}{the donor count}
#'   }
#' @section Interpretation:
#' `enrichment` is `r_obs / r_exp`. A value near 1 means the observed sharing is
#' what independent sampling at these depths and abundances would give. It is
#' not a test, because the expectation has no sampling distribution attached:
#' for that use [matched_background()], which also handles the case where the
#' comparison classes differ in size.
#' @seealso [matched_background()], [private_fraction()], [size_stratum()]
#' @examples
#' occ <- data.frame(
#'   donor = rep(paste0("d", 1:4), each = 5),
#'   clone = c("a","b","c","d","e", "a","b","f","g","h",
#'             "a","c","i","j","k", "b","l","m","n","o"),
#'   count = c(10,5,3,1,1, 8,4,2,1,1, 12,3,2,1,1, 6,2,1,1,1))
#' rs <- recurrence_spectrum(occ)
#' rs$spectrum
#' @export
recurrence_spectrum <- function(occ, k_max = NULL) {
  need <- c("donor", "clone", "count")
  if (!all(need %in% names(occ))) {
    stop("occ must have columns donor, clone and count. Missing: ",
         paste(setdiff(need, names(occ)), collapse = ", "), call. = FALSE)
  }
  occ <- data.table::as.data.table(occ)[, list(count = sum(count)),
                                        by = c("donor", "clone")]
  J <- data.table::uniqueN(occ$donor)
  if (is.null(k_max)) k_max <- J
  k_max <- min(k_max, J)
  if (k_max < 1L) stop("occ holds no donors.", call. = FALSE)

  # Stratum from the largest within-donor count, so a clonotype has one
  # stratum regardless of how many donors carry it.
  cl <- occ[, list(max_count = max(count), K = .N), by = "clone"]
  cl[, "stratum" := size_stratum(max_count)]
  occ <- merge(occ, cl[, c("clone", "stratum"), with = FALSE], by = "clone")

  C <- nrow(cl)
  ks <- seq_len(k_max)
  r_obs <- vapply(ks, function(k) mean(cl$K >= k), numeric(1))

  D <- cl[, list(D_s = .N), by = "stratum"]
  nj <- occ[, list(n_js = data.table::uniqueN(clone)),
            by = c("stratum", "donor")]
  nj <- merge(nj, D, by = "stratum")
  nj[, "p_js" := n_js / D_s]

  exp_counts <- matrix(0, nrow = nrow(D), ncol = k_max,
                       dimnames = list(as.character(D$stratum), ks))
  for (i in seq_len(nrow(D))) {
    pj <- nj[nj$stratum == D$stratum[i], ][["p_js"]]
    tl <- poisbinom_tail(pj)
    for (k in ks) {
      exp_counts[i, k] <- D$D_s[i] *
        if (k + 1L <= length(tl)) tl[k + 1L] else 0
    }
  }
  r_exp <- colSums(exp_counts) / C

  spectrum <- data.table::data.table(
    k = ks,
    n_obs = vapply(ks, function(k) sum(cl$K >= k), numeric(1)),
    n_exp = colSums(exp_counts),
    r_obs = r_obs,
    r_exp = r_exp,
    enrichment = r_obs / r_exp)

  strata <- merge(
    cl[, list(n_clones = .N,
              med_max_count = as.numeric(stats::median(max_count)),
              frac_shared = mean(K >= 2), mean_K = mean(K)),
       by = "stratum"],
    D, by = "stratum")
  data.table::setorderv(strata, "stratum")

  list(spectrum = spectrum[], strata = strata[], clones = cl[], n_donors = J)
}

#' Per-donor private fraction, by leave-one-out construction
#'
#' How much of a donor's repertoire no other donor carries. This is the
#' complement of sharing and it needs no reference graph and no projection,
#' because it is a function of the occurrence table alone:
#'
#' \deqn{\mathrm{private\ clones}_i = \#\{c \in i : K_c = 1\} / \#\{c \in i\}}
#' \deqn{\mathrm{private\ mass}_i = \sum_{c \in i, K_c = 1} n_{ic} / \sum_{c \in i} n_{ic}}
#'
#' Both are reported because they come apart whenever private clonotypes differ
#' in size from shared ones, which is the same abundance effect
#' [recurrence_spectrum()] stratifies for.
#'
#' @param occ A data.frame or data.table with columns `donor`, `clone`, `count`.
#' @return A data.table with one row per donor: n_clones, total_count,
#'   private_clones, private_mass, median_K.
#' @section Why not frac_unmatched:
#' [map_repertoire_distribution()] returns `frac_unmatched`, which is sometimes
#' reached for as a privateness measure. Against a reference built from the same
#' donors it is identically zero, because every clonotype maps by construction.
#' The leave-one-out quantity above is what that statistic is meant to capture.
#' @seealso [recurrence_spectrum()]
#' @examples
#' # Three donors. Clone "a" is in all three, "b" in two, the rest in one each.
#' occ <- data.frame(
#'   donor = c("d1", "d1", "d1", "d2", "d2", "d3", "d3"),
#'   clone = c("a", "b", "p1", "a", "b", "a", "p2"),
#'   count = c(10, 5, 50, 8, 4, 12, 30)
#' )
#' private_fraction(occ)
#' # Notice private_mass exceeds private_clones: the private clones here are
#' # the large ones, which is the abundance effect the two columns separate.
#' @export
private_fraction <- function(occ) {
  need <- c("donor", "clone", "count")
  if (!all(need %in% names(occ))) {
    stop("occ must have columns donor, clone and count. Missing: ",
         paste(setdiff(need, names(occ)), collapse = ", "), call. = FALSE)
  }
  occ <- data.table::as.data.table(occ)[, list(count = sum(count)),
                                        by = c("donor", "clone")]
  K <- occ[, list(K = .N), by = "clone"]
  occ <- merge(occ, K, by = "clone")
  out <- occ[, list(n_clones = .N,
                    total_count = sum(count),
                    private_clones = sum(K == 1) / .N,
                    private_mass = sum(count[K == 1]) / sum(count),
                    median_K = as.numeric(stats::median(K))),
             by = "donor"]
  data.table::setorderv(out, "donor")
  out[]
}

#' Sharing against a depth- and abundance-matched empirical background
#'
#' The test [recurrence_spectrum()] does not provide. A target set of
#' clonotypes is compared against a background set drawn from the same donors
#' and the same abundance strata, so the comparison is not confounded by how
#' deeply each donor was sampled or by how abundant the target clonotypes are.
#'
#' Two properties make this usable where a shared-pool null is not.
#'
#' **Abundance is controlled by reweighting, not by a draw.** Each side's
#' recurrence is counted on the whole set, and the background's rate is then
#' standardised onto the target's own (donor, stratum) composition. Nothing is
#' subsampled, so the estimate is deterministic and `B` and `seed` affect only
#' the legacy schemes below.
#'
#' **The background excludes the target's own clonotypes** and is restricted to
#' the target's donors, so neither side can share by construction.
#'
#' @section Why equal counts were wrong:
#' Up to and including 0.99.4 this function drew `m = min(need, avail)`
#' clonotypes from BOTH pools, described as symmetric matching. It is not
#' symmetric. The target pool in cell (j, s) holds exactly `need` clonotypes,
#' so whenever the background can meet the need, `m == need` and the target is
#' returned whole while the background, holding `avail >> need`, is thinned.
#'
#' Co-occurrence does not survive thinning at the same rate as membership. A
#' clonotype present in exactly i of the matched cells, retained with per-cell
#' probability p, is counted as shared (K >= k) with probability
#' \eqn{P(B(i,p) \ge k)} but counted at all with probability
#' \eqn{1 - (1-p)^i}, so
#'
#' \deqn{r_k(p) = \frac{\sum_i n_i P(B(i,p) \ge k)}{\sum_i n_i (1 - (1-p)^i)}
#'       \approx p^{\,k-1}\,\frac{\sum_i n_i \binom{i}{k}}{\sum_i i\,n_i}
#'       \quad (p \to 0).}
#'
#' One side at \eqn{p = 1} and the other at \eqn{p = m/\mathrm{avail}}
#' therefore scales the ratio by roughly \eqn{p^{-(k-1)}}. The direction
#' depends only on which pool is larger, so the same code inflates where the
#' background is deeper than the target and deflates where it is shallower.
#'
#' `frac_capped` cannot see this. It is `1 - sum(m)/sum(need)`, which reports
#' only the `avail < need` direction; in the other direction it is exactly 0
#' while the bias is at its worst. Read `f_target_med` and `f_bg_med` instead:
#' they are the per-cell retention fractions, and a pair like (1.000, 0.002) is
#' the defect.
#'
#' @param target data.frame or data.table with `donor`, `clone`, `count`.
#' @param background The pool to draw the matched comparison from, same columns.
#' @param B Draws per side, used only by the legacy `scheme` values. Default
#'   200.
#' @param k_max Largest k to report. Defaults to the donor count.
#' @param scheme `"none"` (default) counts both sides whole and standardises
#'   the background onto the target's abundance profile. `"equal_count"` is the
#'   pre-0.99.5 behaviour, biased by the pool-size ratio, retained only to
#'   re-derive published numbers. `"equal_fraction"` draws the same per-cell
#'   fraction from both pools, which removes the pool-size bias but introduces
#'   one that depends on both sides' donor-multiplicity distributions, i.e. on
#'   the quantity being measured. Only `"none"` is unbiased.
#' @param seed Integer seed for the legacy draws, or `NULL` to use
#'   the ambient stream. When supplied, the RNG is seeded for this call
#'   only and the caller's `.Random.seed` is restored on exit. Under
#'   `scheme = "none"` there is no draw and the seed changes nothing.
#' @return A data.table with one row per k. Always: n_matched, n_target,
#'   frac_capped, r_target, r_bg, r_target_lo, r_bg_hi, enrichment, p_perm,
#'   p_method, scheme, f_target_med, f_bg_med, frac_cells_whole_target.
#'   Under `scheme = "none"` also n_bg_used, n_shared_target, n_shared_bg,
#'   enrichment_lo, enrichment_hi, r_bg_std, enrichment_std,
#'   std_weight_covered, r_target_all, r_bg_all, enrichment_all.
#'
#'   Three enrichments, and which to quote. `enrichment` is the headline:
#'   counted whole over the cells both sides populate. `enrichment_std` is the
#'   abundance-controlled reading. `enrichment_all` drops the cell restriction.
#'   Quote `enrichment` with `enrichment_std` beside it, and when they disagree
#'   about which side of 1 the result falls on, report the disagreement.
#'
#' @section What p_perm means:
#' Under the legacy draw schemes `p_perm` compared `r_target` against the
#' spread of the BACKGROUND's own draws. That is Monte Carlo noise in a
#' subsample, not a hypothesis about donor sharing, and with no overlap it pins
#' to `1/(B+1)` whatever the data say. Under `scheme = "none"` it holds a
#' one-sided Fisher exact test on the 2x2 of (shared, not shared) by (target,
#' background). `p_method` says which produced the value. Clonotypes within a
#' donor are correlated, so the Fisher p bounds counting noise only and is
#' optimistic; `enrichment_lo` and `enrichment_hi` carry the Katz 95% interval
#' on the log ratio and inherit the same caveat.
#'
#' @section Reading a zero:
#' A target that shares nothing is not evidence of privateness until the
#' comparison had the power to see sharing. Pair every zero with
#' [min_detectable_enrichment()] on `n_matched` and `r_bg`.
#' @seealso [min_detectable_enrichment()], [recurrence_spectrum()]
#' @examples
#' set.seed(1)
#' # A target that shares nothing, against a background that shares a little.
#' donors <- paste0("d", 1:6)
#' target <- data.frame(
#'   donor = rep(donors, each = 4),
#'   clone = paste0("t", seq_len(24)),
#'   count = rpois(24, 20) + 1
#' )
#' background <- data.frame(
#'   donor = rep(donors, each = 10),
#'   clone = rep(paste0("b", seq_len(10)), times = 6),
#'   count = rpois(60, 20) + 1
#' )
#' matched_background(target, background)
#' # r_target is 0 beyond k = 1 while r_bg is not, so enrichment is 0: this
#' # target shares less than its matched background. Before reading that as
#' # privateness, pair the zero with min_detectable_enrichment(). Do NOT read
#' # frac_capped as the health check: it is 0 here because the background was
#' # deep enough, which is the one case it cannot report on. f_target_med and
#' # f_bg_med are both 1 under the default scheme, because nothing was drawn.
#' @export
matched_background <- function(target, background, B = 200L, k_max = NULL,
                               scheme = c("none", "equal_fraction",
                                          "equal_count"),
                               seed = 42L) {
  scheme <- match.arg(scheme)
  need <- c("donor", "clone", "count")
  for (nm in c("target", "background")) {
    x <- get(nm)
    if (!all(need %in% names(x))) {
      stop(nm, " must have columns donor, clone and count. Missing: ",
           paste(setdiff(need, names(x)), collapse = ", "), call. = FALSE)
    }
  }
  .seed_locally(seed)
  tg <- data.table::as.data.table(target)[, list(count = sum(count)),
                                          by = c("donor", "clone")]
  bg <- data.table::as.data.table(background)[, list(count = sum(count)),
                                              by = c("donor", "clone")]
  bg <- bg[!bg$clone %in% unique(tg$clone) & bg$donor %in% unique(tg$donor), ]
  tg[, "stratum" := size_stratum(count)]
  bg[, "stratum" := size_stratum(count)]

  J <- data.table::uniqueN(tg$donor)
  if (is.null(k_max)) k_max <- J
  k_max <- min(k_max, J)
  ks <- seq_len(k_max)

  needc <- tg[, list(need = data.table::uniqueN(clone)),
              by = c("donor", "stratum")]
  avail <- bg[, list(avail = data.table::uniqueN(clone)),
              by = c("donor", "stratum")]
  cell <- merge(needc, avail, by = c("donor", "stratum"), all.x = TRUE)
  cell[is.na(cell$avail), "avail" := 0L]
  cell[, "m" := pmin(need, avail)]
  total_need <- sum(cell$need)
  cell <- cell[cell$m > 0, ]
  if (!nrow(cell)) {
    return(data.table::data.table(
      k = ks, n_matched = 0L, n_target = data.table::uniqueN(tg$clone),
      frac_capped = 1, r_target = NA_real_, r_bg = NA_real_,
      r_target_lo = NA_real_, r_bg_hi = NA_real_, enrichment = NA_real_,
      p_perm = NA_real_, p_method = NA_character_, scheme = scheme,
      f_target_med = NA_real_, f_bg_med = NA_real_,
      frac_cells_whole_target = NA_real_))
  }

  # The per-cell retention fractions frac_capped is blind to. f_bg below 1
  # with f_target at 1 is the inflating direction and the reverse deflates,
  # so these are the two numbers a screen for the old defect has to read.
  f_t <- cell$m / cell$need
  f_b <- cell$m / cell$avail
  cell_diag <- list(
    f_target_med = stats::median(f_t),
    f_bg_med = stats::median(f_b),
    frac_cells_whole_target = mean(cell$m == cell$need))

  keys <- paste(cell$donor, cell$stratum)
  tkeep <- tg[paste(tg$donor, tg$stratum) %in% keys, ]
  bkeep <- bg[paste(bg$donor, bg$stratum) %in% keys, ]

  if (scheme == "none") {
    kcount <- function(x) {
      if (!nrow(x)) {
        return(data.table::data.table(clone = character(0), K = integer(0),
                                      smax = numeric(0)))
      }
      # .N, not uniqueN(donor): x is already unique by (donor, clone) from
      # the aggregation above, so they agree, and .N takes data.table's
      # GForce path. 5.4 s against 26.3 s on a 1.81M-clonotype background.
      x[, list(K = .N, smax = max(count)), by = "clone"]
    }
    Kt <- kcount(tkeep)
    Kb <- kcount(bkeep)
    # A clonotype's stratum is its largest within-donor count. Pooling the
    # counts across donors would condition the stratum on the outcome.
    if (nrow(Kt)) Kt[, "stratum" := size_stratum(smax)]
    if (nrow(Kb)) Kb[, "stratum" := size_stratum(smax)]
    Ct <- nrow(Kt)
    Cb <- nrow(Kb)
    nts <- vapply(ks, function(k) sum(Kt$K >= k), numeric(1))
    nbs <- vapply(ks, function(k) sum(Kb$K >= k), numeric(1))
    r_t <- if (Ct) nts / Ct else rep(NA_real_, k_max)
    r_b <- if (Cb) nbs / Cb else rep(NA_real_, k_max)

    # Direct standardisation: the background's recurrence reweighted onto the
    # target's own abundance profile. This is what the stratum matching was
    # for, and it needs no draw to do it.
    wt <- if (Ct) Kt[, list(w = .N), by = "stratum"] else data.table::data.table()
    std <- vapply(ks, function(k) {
      if (!Ct || !Cb) return(c(NA_real_, NA_real_))
      b <- Kb[, list(nb = .N, sh = sum(K >= k)), by = "stratum"]
      mm <- merge(wt, b, by = "stratum")
      if (!nrow(mm)) return(c(NA_real_, NA_real_))
      c(sum((mm$w / sum(mm$w)) * (mm$sh / mm$nb)), sum(mm$w) / sum(wt$w))
    }, numeric(2))

    # The same counts with no cell restriction: the full target against the
    # full donor-restricted background. r_target above drops target clonotypes
    # sitting in a (donor, stratum) the background cannot populate, so keeping
    # both means nobody has to re-derive the difference.
    KtA <- kcount(tg)
    KbA <- kcount(bg)
    r_t_all <- if (nrow(KtA)) {
      vapply(ks, function(k) mean(KtA$K >= k), numeric(1))
    } else rep(NA_real_, k_max)
    r_b_all <- if (nrow(KbA)) {
      vapply(ks, function(k) mean(KbA$K >= k), numeric(1))
    } else rep(NA_real_, k_max)

    inf <- vapply(ks, function(k) {
      a <- nts[k]
      c2 <- nbs[k]
      if (!Ct || !Cb) return(c(NA_real_, NA_real_, NA_real_))
      p <- tryCatch(stats::fisher.test(
        matrix(c(a, Ct - a, c2, Cb - c2), 2, 2),
        alternative = "greater")$p.value, error = function(e) NA_real_)
      if (a == 0 || c2 == 0) return(c(p, NA_real_, NA_real_))
      se <- sqrt((Ct - a) / (a * Ct) + (Cb - c2) / (c2 * Cb))
      lr <- log((a / Ct) / (c2 / Cb))
      c(p, exp(lr - 1.959964 * se), exp(lr + 1.959964 * se))
    }, numeric(3))

    out <- data.table::data.table(
      k = ks,
      n_matched = Ct,
      n_target = data.table::uniqueN(tg$clone),
      frac_capped = 1 - sum(cell$m) / total_need,
      r_target = r_t,
      r_bg = r_b,
      r_target_lo = NA_real_,
      r_bg_hi = NA_real_,
      enrichment = r_t / r_b,
      p_perm = inf[1, ],
      p_method = "fisher_1sided",
      scheme = scheme,
      n_bg_used = Cb,
      n_shared_target = nts,
      n_shared_bg = nbs,
      enrichment_lo = inf[2, ],
      enrichment_hi = inf[3, ],
      r_bg_std = std[1, ],
      enrichment_std = r_t / std[1, ],
      std_weight_covered = std[2, ],
      r_target_all = r_t_all,
      r_bg_all = r_b_all,
      enrichment_all = r_t_all / r_b_all)
  } else {
    q <- cell$m / pmax(cell$need, cell$avail)
    n_t <- if (scheme == "equal_count") cell$m else round(q * cell$need)
    n_b <- if (scheme == "equal_count") cell$m else round(q * cell$avail)
    tpool <- split(tg$clone, paste(tg$donor, tg$stratum))
    bpool <- split(bg$clone, paste(bg$donor, bg$stratum))

    draw <- function(pool, n) {
      cl <- unlist(lapply(seq_len(nrow(cell)), function(i) {
        p <- pool[[keys[i]]]
        if (is.null(p) || !length(p) || n[i] < 1) return(character(0))
        sample(p, min(n[i], length(p)))
      }), use.names = FALSE)
      if (!length(cl)) return(rep(NA_real_, k_max))
      K <- as.integer(table(cl))
      vapply(ks, function(k) sum(K >= k) / length(K), numeric(1))
    }

    TT <- matrix(NA_real_, B, k_max)
    BB <- matrix(NA_real_, B, k_max)
    for (b in seq_len(B)) {
      TT[b, ] <- draw(tpool, n_t)
      BB[b, ] <- draw(bpool, n_b)
    }
    r_t <- colMeans(TT, na.rm = TRUE)
    r_b <- colMeans(BB, na.rm = TRUE)

    out <- data.table::data.table(
      k = ks,
      n_matched = sum(n_t),
      n_target = data.table::uniqueN(tg$clone),
      frac_capped = 1 - sum(cell$m) / total_need,
      r_target = r_t,
      r_bg = r_b,
      r_target_lo = apply(TT, 2, stats::quantile, 0.025, na.rm = TRUE),
      r_bg_hi = apply(BB, 2, stats::quantile, 0.975, na.rm = TRUE),
      enrichment = r_t / r_b,
      p_perm = vapply(ks, function(k) {
        v <- BB[, k]
        v <- v[is.finite(v)]
        t0 <- r_t[k]
        if (!is.finite(t0) || !length(v)) return(NA_real_)
        (1 + sum(v >= t0)) / (1 + length(v))
      }, numeric(1)),
      p_method = "bg_draw_quantile",
      scheme = scheme)
  }
  for (nm in names(cell_diag)) {
    data.table::set(out, j = nm, value = cell_diag[[nm]])
  }
  out[]
}

#' Smallest enrichment a comparison could have detected
#'
#' A class with `n_matched` clonotypes against a background sharing rate `r_bg`
#' expects \eqn{n \cdot r_{bg} \cdot E} shared clonotypes under enrichment E.
#' Treating that count as Poisson, at least one shared clonotype appears with
#' probability \eqn{1 - e^{-\lambda}}, so power \eqn{1 - \beta} needs
#' \eqn{\lambda \ge -\log(\beta)} and
#'
#' \deqn{E_{min} = \frac{-\log(1 - \mathrm{power})}{n \cdot r_{bg}}.}
#'
#' At the default 80% power the numerator is 1.609.
#'
#' Reporting this next to every zero is what separates "measured as private"
#' from "too few donors to tell". A class whose `E_min` exceeds the enrichment
#' seen anywhere else in the data has not been measured.
#'
#' @param n_matched Matched clonotype count, from [matched_background()].
#' @param r_bg Background sharing rate at the same k.
#' @param power Target power. Default 0.8.
#' @return Numeric, the smallest detectable enrichment, `NA` where
#'   `n_matched * r_bg` is zero.
#' @examples
#' # 300 clonotypes against a background rate of 0.002 can only see a 2.7x
#' # enrichment, so a zero here is uninformative.
#' min_detectable_enrichment(300, 0.002)
#' @seealso [matched_background()]
#' @export
min_detectable_enrichment <- function(n_matched, r_bg, power = 0.8) {
  if (any(power <= 0 | power >= 1)) {
    stop("power must be in (0, 1).", call. = FALSE)
  }
  lambda <- -log(1 - power)
  ifelse(n_matched * r_bg > 0, lambda / (n_matched * r_bg), NA_real_)
}
