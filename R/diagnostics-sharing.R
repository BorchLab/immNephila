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
#' **The matching is symmetric and capped.** For each (donor, stratum) cell the
#' draw size is `m = min(need, avail)`, applied to BOTH sides. Drawing the
#' target at full size and the background at whatever is available compares two
#' different sample sizes, and sharing rates are not invariant to that. The
#' returned `frac_capped` says how much of the target the cap removed; a large
#' value means the background could not match the target and the comparison is
#' thin rather than negative.
#'
#' **The background excludes the target's own clonotypes** and is restricted to
#' the target's donors, so neither side can share by construction.
#'
#' @param target data.frame or data.table with `donor`, `clone`, `count`.
#' @param background The pool to draw the matched comparison from, same columns.
#' @param B Draws per side. Default 200.
#' @param k_max Largest k to report. Defaults to the donor count.
#' @param seed RNG seed.
#' @return A data.table with one row per k: n_matched, n_target, frac_capped,
#'   r_target, r_bg, r_target_lo, r_bg_hi, enrichment, p_perm.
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
#' # B is small here to keep the example quick; use the default for real work.
#' matched_background(target, background, B = 20)
#' # r_target is 0 beyond k = 1 while r_bg is not, so enrichment is 0: this
#' # target shares less than its matched background. Before reading that as
#' # privateness, check frac_capped (0 here, so the background did match the
#' # target) and pair the zero with min_detectable_enrichment().
#' @export
matched_background <- function(target, background, B = 200L, k_max = NULL,
                               seed = 42L) {
  need <- c("donor", "clone", "count")
  for (nm in c("target", "background")) {
    x <- get(nm)
    if (!all(need %in% names(x))) {
      stop(nm, " must have columns donor, clone and count. Missing: ",
           paste(setdiff(need, names(x)), collapse = ", "), call. = FALSE)
    }
  }
  set.seed(seed)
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
      p_perm = NA_real_))
  }

  tpool <- split(tg$clone, paste(tg$donor, tg$stratum))
  bpool <- split(bg$clone, paste(bg$donor, bg$stratum))
  keys <- paste(cell$donor, cell$stratum)

  draw <- function(pool) {
    cl <- unlist(lapply(seq_len(nrow(cell)), function(i) {
      p <- pool[[keys[i]]]
      if (is.null(p) || !length(p)) return(character(0))
      sample(p, min(cell$m[i], length(p)))
    }), use.names = FALSE)
    if (!length(cl)) return(rep(NA_real_, k_max))
    K <- as.integer(table(cl))
    vapply(ks, function(k) sum(K >= k) / length(K), numeric(1))
  }

  TT <- matrix(NA_real_, B, k_max)
  BB <- matrix(NA_real_, B, k_max)
  for (b in seq_len(B)) {
    TT[b, ] <- draw(tpool)
    BB[b, ] <- draw(bpool)
  }
  r_t <- colMeans(TT, na.rm = TRUE)
  r_b <- colMeans(BB, na.rm = TRUE)

  data.table::data.table(
    k = ks,
    n_matched = sum(cell$m),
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
    }, numeric(1)))[]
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
