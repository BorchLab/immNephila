# Every function here that takes `seed` must seed for its own draws and leave
# the caller's stream exactly as it found it. Seeding without restoring means
# a script that seeds once gets a different answer depending on whether it
# called one of these at all, which is a defect that moves a number silently.

# One call per seeded function, built small so the file runs fast.
seeded_calls <- function() {
  tg <- data.table::data.table(
    donor = rep(c("a", "b", "c"), each = 20),
    clone = paste0("t", seq_len(60)), count = rep(c(1, 5, 20), 20))
  bg <- data.table::data.table(
    donor = rep(c("a", "b", "c"), each = 40),
    clone = paste0("b", seq_len(120)), count = rep(c(1, 5, 20), 40))

  lab <- rep(letters[1:4], each = 10)
  from <- seq_len(39L)
  to <- 2:40

  M <- matrix(stats::rnorm(40 * 3), nrow = 40)
  y <- rep(c(TRUE, FALSE), each = 20)

  g <- igraph::sample_gnp(40, 0.1)

  list(
    matched_background = function(seed)
      matched_background(tg, bg, B = 5L, seed = seed),
    purity_loo = function(seed)
      purity_loo(lab, from, to, n = 40L, B = 5L, seed = seed),
    family_null = function(seed)
      family_null(M, y, B = 20L, seed = seed),
    noise_floor = function(seed)
      noise_floor(rep(c(1, 4, 9), 20), depth = 20, reps = 3L, seed = seed),
    detect_communities = function(seed)
      detect_communities(g, seed = seed),
    rarefy_counts = function(seed)
      rarefy_counts(rep(c(1, 4, 9), 20), depth = 20, seed = seed)
  )
}

test_that("a seeded call leaves the caller's RNG stream untouched", {
  calls <- seeded_calls()
  for (nm in names(calls)) {
    set.seed(99)
    before <- get(".Random.seed", envir = .GlobalEnv)
    invisible(suppressWarnings(calls[[nm]](42L)))
    after <- get(".Random.seed", envir = .GlobalEnv)
    expect_identical(after, before, label = nm)
  }
})

test_that("a seeded call draws the same numbers the caller would have drawn", {
  # The sharper form of the test above: the next draw after the call must be
  # the draw the caller would have got with no call in between.
  calls <- seeded_calls()
  for (nm in names(calls)) {
    set.seed(99)
    invisible(suppressWarnings(calls[[nm]](42L)))
    with_call <- stats::runif(3)
    set.seed(99)
    without_call <- stats::runif(3)
    expect_identical(with_call, without_call, label = nm)
  }
})

test_that("a seeded call is still reproducible across calls", {
  calls <- seeded_calls()
  for (nm in names(calls)) {
    a <- suppressWarnings(calls[[nm]](42L))
    b <- suppressWarnings(calls[[nm]](42L))
    expect_equal(a, b, label = nm)
  }
})

test_that("a seeded call leaves no .Random.seed behind in a fresh session", {
  # A session that has not drawn a random number has no .Random.seed. A call
  # that seeds must remove it again rather than leave one behind, or the
  # session stops being fresh because something was measured in it.
  calls <- seeded_calls()
  for (nm in names(calls)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    invisible(suppressWarnings(calls[[nm]](42L)))
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
                 label = nm)
  }
  set.seed(1)
})

test_that("seed = NULL draws from the ambient stream instead of seeding", {
  # Two calls with seed = NULL from the same ambient state agree, and two from
  # different ambient states do not. That is what distinguishes using the
  # caller's stream from ignoring it.
  set.seed(11)
  a <- noise_floor(rep(c(1, 4, 9), 20), depth = 20, reps = 3L, seed = NULL)
  set.seed(11)
  b <- noise_floor(rep(c(1, 4, 9), 20), depth = 20, reps = 3L, seed = NULL)
  expect_equal(a, b)

  set.seed(12)
  c3 <- noise_floor(rep(c(1, 4, 9), 20), depth = 20, reps = 3L, seed = NULL)
  expect_false(isTRUE(all.equal(a$mean_dist, c3$mean_dist)))
})
