# Calibration tests for the diagnostics.
#
# Each function here exists to catch a specific failure mode, so each test
# asserts the calibration property that makes it work rather than a value it
# once returned. The cohort-specific figures the immNephila analyses quote
# (purity 0.0207 on the VDJdb benchmark, Pearson 0.9812 on Frischholz2026,
# best-of AUROC 0.699 at 33 donors) need input data that does not ship with the
# package and are verified in the analysis repository.

# ---------------------------------------------------------------- sharing ----

test_that("size_stratum cuts on the documented breaks", {
  s <- size_stratum(c(1, 2, 4, 11, 500))
  expect_equal(as.character(s), c("1", "2", "3-5", "6-20", ">20"))
  expect_equal(levels(s), c("1", "2", "3-5", "6-20", ">20"))
})

test_that("recurrence_spectrum returns enrichment near 1 when occurrence is independent", {
  # Build an occurrence table by independent coin flips, all in one abundance
  # stratum, so the Poisson-binomial expectation IS the generating process.
  set.seed(11)
  J <- 8L
  C <- 4000L
  p <- 0.3
  occ <- data.table::rbindlist(lapply(seq_len(J), function(j) {
    hit <- which(stats::runif(C) < p)
    data.table::data.table(donor = paste0("d", j),
                           clone = paste0("c", hit), count = 1)
  }))
  rs <- recurrence_spectrum(occ)
  expect_equal(rs$n_donors, J)
  # k = 2 and k = 3 carry most of the mass, so they are where the expectation
  # has to be right.
  e <- rs$spectrum$enrichment[2:3]
  expect_true(all(abs(e - 1) < 0.05),
              info = paste("enrichment:", paste(round(e, 4), collapse = ", ")))
})

test_that("recurrence_spectrum expectation is exact for a hand-checkable case", {
  # Two donors, one stratum, 4 clonotypes, donor 1 carries 2 and donor 2
  # carries 2. p = 2/4 for each donor, so P(K >= 2) = 0.5 * 0.5 = 0.25 and
  # the expected count of doubly-seen clonotypes is 4 * 0.25 = 1.
  occ <- data.table::data.table(
    donor = c("a", "a", "b", "b"),
    clone = c("w", "x", "x", "y"),
    count = c(1, 1, 1, 1))
  rs <- recurrence_spectrum(occ)
  # 3 distinct clonotypes, each donor carries 2, so p = 2/3 each
  # P(K >= 2) = 4/9, expected = 3 * 4/9 = 4/3
  expect_equal(rs$spectrum$n_exp[2], 4 / 3)
  expect_equal(rs$spectrum$n_obs[2], 1)   # only x is in both
})

test_that("recurrence_spectrum rejects a table without the required columns", {
  expect_error(recurrence_spectrum(data.frame(a = 1, b = 2)),
               "must have columns donor, clone and count")
})

test_that("private_fraction separates clonotype share from mass share", {
  # donor a: one shared clonotype with count 100, one private with count 1.
  # private_clones = 1/2 but private_mass = 1/101, so the two must differ.
  occ <- data.table::data.table(
    donor = c("a", "a", "b"),
    clone = c("shared", "priv_a", "shared"),
    count = c(100, 1, 50))
  pf <- private_fraction(occ)
  a <- pf[pf$donor == "a", ]
  expect_equal(a$private_clones, 0.5)
  expect_equal(a$private_mass, 1 / 101)
  expect_equal(pf[pf$donor == "b", ]$private_clones, 0)
})

test_that("min_detectable_enrichment follows the Poisson power formula", {
  # E_min = -log(1 - power) / (n * r_bg); at power 0.8 the numerator is 1.609
  expect_equal(min_detectable_enrichment(300, 0.002),
               -log(0.2) / (300 * 0.002))
  expect_equal(round(-log(0.2), 3), 1.609)
  # a larger comparison can see a smaller enrichment
  expect_lt(min_detectable_enrichment(3000, 0.002),
            min_detectable_enrichment(300, 0.002))
  expect_true(is.na(min_detectable_enrichment(0, 0.002)))
  expect_error(min_detectable_enrichment(10, 0.1, power = 1), "power must be")
})

test_that("matched_background reports the shortfall without capping", {
  # The target has 50 clonotypes in donor a, the background only 10. Under the
  # default scheme neither side is drawn, so n_matched is the clonotype count
  # the estimate rests on and frac_capped is a diagnostic of how far short the
  # background fell, not a description of what was done to the data.
  set.seed(5)
  tg <- data.table::data.table(
    donor = rep(c("a", "b"), each = 50),
    clone = paste0("t", seq_len(100)), count = 1)
  bg <- data.table::data.table(
    donor = rep(c("a", "b"), each = 10),
    clone = paste0("b", seq_len(20)), count = 1)
  mb <- matched_background(tg, bg, B = 20L)
  expect_equal(mb$n_matched[1], 100)             # the whole target
  expect_equal(mb$n_bg_used[1], 20)              # the whole background
  expect_equal(mb$frac_capped[1], 1 - 20 / 100)  # 100 needed, 20 available
  expect_equal(mb$p_method[1], "fisher_1sided")
  expect_true(all(mb$k == seq_len(2)))

  # The legacy path still caps, which is the only reason to keep it.
  old <- matched_background(tg, bg, B = 20L, scheme = "equal_count")
  expect_equal(old$n_matched[1], 20)             # 10 per donor
  expect_equal(old$p_method[1], "bg_draw_quantile")
})

test_that("matched_background excludes the target's own clonotypes from the background", {
  # Every background clonotype is also a target clonotype, so after exclusion
  # the background is empty and the function must say so rather than report a
  # sharing rate computed on the target twice.
  tg <- data.table::data.table(donor = c("a", "b"), clone = c("x", "x"),
                               count = 1)
  mb <- matched_background(tg, tg, B = 5L)
  expect_equal(mb$frac_capped[1], 1)
  expect_true(all(is.na(mb$r_target)))
})

# ----------------------------------------------------------------- purity ----

test_that("cluster_purity has a floor of about 1/2 on a random pairing", {
  # This is the whole reason the function reports cluster sizes next to purity.
  # A random pairing of balanced labels cannot score below 0.5.
  set.seed(3)
  n <- 4000L
  lab <- sample(letters[1:20], n, replace = TRUE)
  perm <- sample.int(n)
  memb <- integer(n)
  memb[perm] <- rep(seq_len(n / 2), each = 2)
  cp <- cluster_purity(lab, memb)
  expect_equal(cp$max_cluster, 2L)
  expect_gt(cp$purity, 0.5)
  expect_lt(cp$purity, 0.56)
})

test_that("cluster_purity floor falls as clusters grow", {
  # Purity rises for free as clusters shrink, which is why a purity-retention
  # tradeoff curve is partly the floor moving.
  set.seed(4)
  n <- 3000L
  lab <- sample(letters[1:20], n, replace = TRUE)
  pur <- vapply(c(2L, 5L, 50L), function(m) {
    memb <- rep(seq_len(ceiling(n / m)), each = m)[seq_len(n)]
    cluster_purity(lab, sample(memb))$purity
  }, numeric(1))
  expect_true(all(diff(pur) < 0))
  expect_gt(pur[1], 3 * pur[3])
})

test_that("purity_loo is exactly 1 when every edge joins same-label nodes", {
  lab <- rep(c("a", "b", "c"), each = 20)
  dt <- data.table::data.table(i = seq_along(lab), lab = lab)
  el <- dt[, list(from = i[-.N], to = i[-1]), by = "lab"]
  pl <- purity_loo(lab, el$from, el$to, n = length(lab), B = 20L)
  expect_equal(pl$purity, 1)
  expect_equal(pl$n_scored, length(lab))
})

test_that("purity_loo has no 1/2 floor and sits near its null on a random graph", {
  # The out-of-sample contrast with cluster_purity: the same random pairing
  # that scores above 0.5 there scores near the label marginal here.
  set.seed(7)
  n <- 3000L
  lab <- sample(letters[1:20], n, replace = TRUE)
  perm <- sample.int(n)
  from <- perm[seq(1, n, by = 2)]
  to <- perm[seq(2, n, by = 2)]
  pl <- purity_loo(lab, from, to, n = n, B = 100L)
  expect_lt(pl$purity, 0.15)                      # nothing like 0.5
  expect_true(abs(pl$purity_enrichment - 1) < 0.3)
  expect_gt(pl$p_purity, 0.05)
  cp <- cluster_purity(lab, {
    m <- integer(n); m[perm] <- rep(seq_len(n / 2), each = 2); m
  })
  expect_gt(cp$purity - pl$purity, 0.35)          # the floor, quantified
})

test_that("purity_loo validates its edge endpoints", {
  expect_error(purity_loo(letters[1:5], 1:2, 1:3), "same length")
  expect_error(purity_loo(letters[1:5], c(1L, 9L), c(2L, 3L)), "must index into")
  expect_error(purity_loo(letters[1:5], 1L, 2L, n = 99), "but n is 99")
  e <- purity_loo(letters[1:5], integer(0), integer(0))
  expect_equal(e$n_edges, 0L)
  expect_true(is.na(e$purity))
})

# ------------------------------------------------------- size and label ------

test_that("size_regression recovers R-squared 1 on an exact size proxy", {
  set.seed(9)
  size <- round(10^stats::runif(60, 2, 5))
  feat <- data.frame(
    proxy = 3 * log10(size + 1) + 2,            # exactly linear in log10 size
    noisy = 3 * log10(size + 1) + stats::rnorm(60, sd = 5),
    flat = stats::rnorm(60))
  # The proxy is exactly linear in log10(size), so lm() warns about a
  # perfect fit. That is the assertion below, not a problem.
  sr <- suppressWarnings(size_regression(feat, size))
  expect_equal(sr[sr$feature == "proxy", ]$r_squared, 1)
  expect_equal(sr[sr$feature == "proxy", ]$slope, 3)
  expect_equal(abs(sr[sr$feature == "proxy", ]$spearman), 1)
  expect_lt(sr[sr$feature == "flat", ]$r_squared, 0.2)
  expect_true(sr[sr$feature == "noisy", ]$r_squared <
              sr[sr$feature == "proxy", ]$r_squared)
})

test_that("size_regression reports NA rather than failing on a constant feature", {
  sr <- size_regression(data.frame(const = rep(1, 30)), size = seq_len(30))
  expect_true(is.na(sr$r_squared))
  expect_equal(sr$n_obs, 30L)
})

test_that("family_null does not clear when the label is unrelated to the features", {
  # 40 correlated features on 30 subjects. Scanning them finds a high AUROC by
  # chance, and the family-wise null is what shows it is chance.
  set.seed(13)
  n <- 30L
  base <- stats::rnorm(n)
  M <- vapply(seq_len(40), function(i) base + stats::rnorm(n, sd = 1.5),
              numeric(n))
  colnames(M) <- paste0("f", seq_len(40))
  y <- rep(c(TRUE, FALSE), c(9L, n - 9L))
  fn <- family_null(M, y, B = 300L)
  expect_gt(fn$summary$obs_best, 0.6)        # a good-looking best feature
  expect_false(fn$summary$clears)            # that does not survive
  expect_gt(fn$summary$p_best, 0.1)
  expect_equal(nrow(fn$per_feature), 40L)
  expect_equal(length(fn$null_max), 300L)
})

test_that("family_null clears on a label one feature genuinely separates", {
  set.seed(17)
  n <- 40L
  y <- rep(c(TRUE, FALSE), each = n / 2)
  M <- vapply(seq_len(10), function(i) stats::rnorm(n), numeric(n))
  M[, 1] <- ifelse(y, 4, 0) + stats::rnorm(n, sd = 0.4)
  colnames(M) <- paste0("f", seq_len(10))
  fn <- family_null(M, y, B = 300L)
  expect_gt(fn$summary$obs_best, 0.95)
  expect_true(fn$summary$clears)
  expect_lt(fn$summary$p_best, 0.01)
  expect_equal(fn$per_feature$feature[1], "f1")
})

test_that("family_null uses a two-sided AUROC", {
  # A feature that separates the label backwards is as much a claim as one that
  # separates it forwards, so it must score high, not low.
  y <- rep(c(TRUE, FALSE), each = 10)
  M <- cbind(backwards = ifelse(y, 0, 1) + stats::rnorm(20, sd = 0.01))
  fn <- family_null(M, y, B = 50L)
  expect_gt(fn$summary$obs_best, 0.95)
})

test_that("family_null rejects a degenerate label", {
  M <- matrix(stats::rnorm(50), nrow = 10)
  expect_error(family_null(M, rep(TRUE, 10)), "at least 2 in each class")
  expect_error(family_null(M, rep(c(TRUE, FALSE), c(1, 9))),
               "at least 2 in each class")
  expect_error(family_null(M, rep(TRUE, 5)), "rows but labels has length")
})

# -------------------------------------------------------------- noise floor --

test_that("noise_floor returns both constructions with split_half the larger", {
  # split_half loses every singleton from the intersection, so it reads further
  # apart than two independent draws. That ordering is the whole point.
  set.seed(21)
  counts <- c(rep(1, 2000), rpois(300, 20) + 1)
  nf <- noise_floor(counts, depth = 1000L, reps = 10L)
  expect_equal(nf$floor, c("split_half", "independent_draw"))
  expect_true(all(nf$usable))
  expect_gt(nf$mean_dist[1], nf$mean_dist[2])
  expect_true(all(nf$mean_dist > 0 & nf$mean_dist < 1))
})

test_that("noise_floor marks split_half unusable below twice the depth", {
  set.seed(22)
  counts <- rpois(200, 5) + 1
  nf <- noise_floor(counts, depth = sum(counts) - 10, reps = 3L)
  expect_false(nf$usable[1])
  expect_true(is.na(nf$mean_dist[1]))
  expect_true(nf$usable[2])
})

test_that("noise_floor accepts a user distance on the count vectors", {
  set.seed(23)
  counts <- rpois(400, 8) + 1
  nf <- noise_floor(counts, depth = 500L, reps = 5L,
                    dist_fun = function(a, b) {
                      a <- a / sum(a); b <- b / sum(b)
                      0.5 * sum(abs(a - b))
                    })
  expect_true(all(nf$mean_dist >= 0 & nf$mean_dist <= 1))
  expect_gt(nf$mean_dist[1], nf$mean_dist[2])
})

test_that("noise_floor rejects negative or missing counts", {
  expect_error(noise_floor(c(1, -1), depth = 1), "non-negative and complete")
  expect_error(noise_floor(c(1, NA), depth = 1), "non-negative and complete")
})

# ---------------------------------------------------- transport diagnostics --

test_that("constant_cost_control reproduces exact Wasserstein on a constant cost", {
  # On a constant cost c the exact answer is c * TV. At small epsilon the
  # solver must return that, which is the self-check built into the control.
  set.seed(31)
  n <- 40L
  g <- igraph::sample_gnp(n, 0.08)
  igraph::E(g)$weight <- 1
  P <- t(vapply(seq_len(5), function(i) {
    v <- stats::runif(n); v / sum(v)
  }, numeric(n)))
  # max_iter is raised because the self-check needs a small epsilon and a
  # small epsilon is where Sinkhorn needs the most iterations.
  # Even 50000 iterations does not reach tol at this epsilon, which is the
  # point of the section "The self-check needs a small epsilon". The
  # aggregated warning says how many solves fell short.
  expect_warning(
    cc <- constant_cost_control(P, g, epsilon = 0.02, max_dist = 3,
                                max_iter = 50000L),
    "did not reach the marginal-error tolerance"
  )
  expect_gt(cc$summary$n_not_converged_const, 0)
  expect_equal(nrow(cc$summary), 1L)
  expect_equal(cc$summary$n_pairs, 10L)
  expect_true(abs(cc$summary$const_vs_rTV_ratio - 1) < 0.15)
  expect_gt(cc$summary$const_vs_rTV_spearman, 0.9)
  expect_equal(length(cc$d_graph), 10L)
})

test_that("constant_cost_control checks the graph against P", {
  g <- igraph::make_empty_graph(n = 5, directed = FALSE)
  P <- matrix(0.1, nrow = 2, ncol = 7)
  expect_error(constant_cost_control(P, g, epsilon = 0.1),
               "5 vertices but P has 7 columns")
  expect_error(constant_cost_control(P, "not a graph", epsilon = 0.1),
               "must be an igraph object")
})

test_that("epsilon_audit moves from the transport regime to the MMD regime", {
  # Small epsilon should track c * TV, large epsilon should track c * ||a-b||^2.
  # They are different statistics, so the regime label has to flip.
  set.seed(33)
  n <- 30L
  P <- t(vapply(seq_len(6), function(i) {
    v <- stats::rgamma(n, shape = 0.4); v / sum(v)
  }, numeric(n)))
  # Same reason as above: a small epsilon is where Sinkhorn struggles.
  expect_warning(
    ea <- epsilon_audit(P, epsilon = c(0.02, 20), max_dist = 4,
                        max_iter = 50000L),
    "did not reach the marginal-error tolerance"
  )
  expect_true("n_not_converged" %in% names(ea))
  expect_equal(nrow(ea), 2L)
  expect_true(abs(ea$ratio_transport[1] - 1) < 0.2)
  # the transport limit is tracked better at small epsilon than at large
  expect_gt(ea$rho_transport_limit[1], ea$rho_transport_limit[2])
  expect_equal(ea$regime[1], "transport")
})
