# The equal-count draw was not symmetric, and this file is what says so.
#
# Up to 0.99.5 matched_background() drew m = min(need, avail) from both pools.
# The target pool in a cell holds exactly `need` clonotypes, so wherever the
# background could meet the need the target was returned WHOLE while the
# background was thinned. Co-occurrence does not survive thinning at the same
# rate as membership, so the ratio moved with the pool-size ratio.
#
# The fixture below has a known answer. The target is 200 clonotypes each in
# exactly 2 of 10 donors, so r_target = 1 by construction. The background holds
# a * J clonotypes of which 10% sit in 2 donors, so r_bg = 0.1 at every size.
# True enrichment is 10, whatever the background pool size.

make_target <- function(J = 10L, n = 200L) {
  donors <- paste0("d", seq_len(J))
  pairs <- cbind(rep(seq_len(J), length.out = n),
                 rep(seq_len(J), length.out = n) %% J + 1L)
  data.table::data.table(
    donor = donors[c(pairs[, 1], pairs[, 2])],
    clone = rep(paste0("t", seq_len(n)), 2L),
    count = 1)
}

make_background <- function(a, J = 10L) {
  # a * J clonotypes per donor; the first 10% of each donor's block is also
  # placed in the next donor, so exactly 10% of distinct clonotypes recur.
  donors <- paste0("d", seq_len(J))
  n_sh <- max(1L, round(a * 0.1))
  rows <- lapply(seq_len(J), function(j) {
    cl <- paste0("b", j, "_", seq_len(a))
    data.table::rbindlist(list(
      data.table::data.table(donor = donors[j], clone = cl, count = 1),
      data.table::data.table(donor = donors[j %% J + 1L],
                             clone = cl[seq_len(n_sh)], count = 1)))
  })
  data.table::rbindlist(rows)
}

test_that("the default scheme is unbiased in the background pool size", {
  tg <- make_target()
  sizes <- c(25L, 100L, 400L, 1600L)
  # The fixture's own answer, counted not assumed: r_target is 1 and r_bg is
  # the share of distinct background clonotypes placed in two donors. Rounding
  # in make_background() puts that near 0.1 but not exactly on it at a = 25.
  truth <- vapply(sizes, function(a) {
    b <- make_background(a)
    K <- b[, list(K = data.table::uniqueN(donor)), by = "clone"]
    1 / mean(K$K >= 2)
  }, numeric(1))
  got <- vapply(sizes, function(a) {
    matched_background(tg, make_background(a), k_max = 2L)[k == 2]$enrichment
  }, numeric(1))
  expect_equal(got, truth, tolerance = 1e-8)
  # And it is flat once the fixture is flat: the last three are all exactly 10.
  expect_equal(got[2:4], rep(10, 3), tolerance = 1e-8)
})

test_that("equal_count still traces the defect, which is why it is kept", {
  tg <- make_target()
  got <- vapply(c(25L, 100L, 400L, 1600L), function(a) {
    matched_background(tg, make_background(a), B = 100L, k_max = 2L,
                       scheme = "equal_count", seed = 1L)[k == 2]$enrichment
  }, numeric(1))
  # Monotone in the pool size, and far above the truth of 10 at the deep end.
  expect_true(all(diff(got) > 0))
  expect_gt(got[4], 5 * got[1])
})

test_that("the default scheme is deterministic", {
  tg <- make_target(); bg <- make_background(100L)
  a <- matched_background(tg, bg, B = 7L, k_max = 2L, seed = 1L)[k == 2]
  b <- matched_background(tg, bg, B = 9999L, k_max = 2L, seed = 99L)[k == 2]
  expect_equal(a$enrichment, b$enrichment)
  expect_equal(a$r_bg, b$r_bg)
})

test_that("the per-cell retention fractions are reported and frac_capped is not the screen", {
  tg <- make_target()
  mb <- matched_background(tg, make_background(400L), k_max = 2L,
                           scheme = "equal_count", seed = 1L)[k == 2]
  # The inflating direction: target taken whole, background thinned hard.
  expect_equal(mb$f_target_med, 1)
  expect_lt(mb$f_bg_med, 0.2)
  # And frac_capped sees none of it.
  expect_equal(mb$frac_capped, 0)
})

test_that("seeding is local under every scheme", {
  tg <- make_target(); bg <- make_background(100L)
  for (sc in c("none", "equal_count", "equal_fraction")) {
    set.seed(123)
    before <- .Random.seed
    invisible(matched_background(tg, bg, B = 5L, k_max = 2L, scheme = sc,
                                 seed = 7L))
    expect_identical(.Random.seed, before, info = sc)
  }
})
