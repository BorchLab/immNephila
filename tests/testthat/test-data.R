# tests/testthat/test-data.R

# --------------------------------------------------------------------------
# nephila_example dataset
# --------------------------------------------------------------------------

test_that("nephila_example loads successfully", {
  data(nephila_example, envir = environment())
  expect_true(exists("nephila_example", envir = environment()))
  expect_s3_class(nephila_example, "data.frame")
})

test_that("nephila_example has expected columns", {
  data(nephila_example, envir = environment())
  expected_cols <- c("cdr3_aa", "v_gene", "count", "sample_id",
                     "timepoint", "group")
  for (col in expected_cols) {
    expect_true(col %in% names(nephila_example),
                info = paste("Missing column:", col))
  }
})

test_that("nephila_example has non-zero rows", {
  data(nephila_example, envir = environment())
  expect_true(nrow(nephila_example) > 0)
})

test_that("nephila_example has expected sample structure", {
  data(nephila_example, envir = environment())

  samples <- unique(nephila_example$sample_id)
  # 5 patients x 2 timepoints = 10 samples
  expect_equal(length(samples), 10)

  # Check timepoints
  timepoints <- unique(nephila_example$timepoint)
  expect_true(all(c("pre", "post") %in% timepoints))

  # Check groups
  groups <- unique(nephila_example$group)
  expect_true(all(c("stable", "rejection") %in% groups))
})

test_that("nephila_example cdr3_aa are valid amino acid sequences", {
  data(nephila_example, envir = environment())

  # All should be non-empty strings
  expect_true(all(nchar(nephila_example$cdr3_aa) > 0))

  # All should contain only valid amino acid characters
  valid_aa <- "^[ACDEFGHIKLMNPQRSTVWXY]+$"
  expect_true(all(grepl(valid_aa, nephila_example$cdr3_aa)))
})

test_that("nephila_example counts are positive integers", {
  data(nephila_example, envir = environment())

  expect_true(all(nephila_example$count > 0))
  expect_true(all(nephila_example$count == as.integer(nephila_example$count)))
})

test_that("nephila_example v_gene entries are non-empty", {
  data(nephila_example, envir = environment())

  expect_true(all(!is.na(nephila_example$v_gene)))
  expect_true(all(nchar(nephila_example$v_gene) > 0))
})

test_that("nephila_example has both stable and rejection patients", {
  data(nephila_example, envir = environment())

  stable_patients <- unique(nephila_example$sample_id[
    nephila_example$group == "stable"
  ])
  rejection_patients <- unique(nephila_example$sample_id[
    nephila_example$group == "rejection"
  ])

  # At least 2 samples per group (one pre, one post per patient minimum)
  expect_true(length(stable_patients) >= 2)
  expect_true(length(rejection_patients) >= 2)
})

test_that("nephila_example each sample has multiple clonotypes", {
  data(nephila_example, envir = environment())

  sample_sizes <- tapply(nephila_example$cdr3_aa, nephila_example$sample_id,
                          length)
  # Each sample should have at least a handful of clonotypes
  expect_true(all(sample_sizes >= 10))
})

test_that("nephila_example group is consistent within patient", {
  data(nephila_example, envir = environment())

  # Extract patient IDs from sample_id (remove _pre/_post suffix)
  patients <- sub("_(pre|post)$", "", nephila_example$sample_id)
  nephila_example$patient <- patients

  # Each patient should have exactly one group
  groups_per_patient <- tapply(nephila_example$group, nephila_example$patient,
                                function(x) length(unique(x)))
  expect_true(all(groups_per_patient == 1))
})
