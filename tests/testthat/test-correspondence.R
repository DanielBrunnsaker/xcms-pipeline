test_that("build_feature_table adds a Blank count (blank files with a detected peak) only when there are blanks", {
  skip_if_not_installed("xcms")
  defs <- data.frame(mzmed = c(100, 200), npeaks = c(4, 2), Sample = c(1, 1), sQC = c(1, 1), row.names = c("FT1", "FT2"))
  defs$peakidx <- list(1:4, 5:6)
  # Files: Sample, Blank, sQC, Blank. NA in `detected` = gap-filled.
  all_values <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), nrow = 2)
  detected <- all_values
  detected[2, c(2, 4)] <- NA
  local_mocked_bindings(
    featureDefinitions = function(object, ...) defs,
    featureValues = function(object, value = "into", filled = TRUE, ...) if (filled) all_values else detected,
    .package = "xcms"
  )

  ft <- build_feature_table(NULL, c("S1", "B1", "Q1", "B2"), c("Sample", "Blank", "sQC", "Blank"))
  expect_equal(ft$Blank, c(2, 0))
  expect_equal(ft$n_filled, c(0, 2))
  expect_equal(names(ft)[1:5], c("feature", "mzmed", "npeaks", "Sample", "sQC"))

  no_blanks <- build_feature_table(NULL, c("S1", "S2", "Q1", "S3"), c("Sample", "Sample", "sQC", "Sample"))
  expect_false("Blank" %in% names(no_blanks))
})

test_that("correspondence_groups leaves blanks and failed injections out of every group", {
  types <- c("Sample", "Blank", "sQC", "Sample")
  expect_equal(correspondence_groups(types), c("Sample", NA, "sQC", "Sample"))
  expect_equal(correspondence_groups(types, c(FALSE, FALSE, TRUE, NA)), c("Sample", NA, NA, "Sample"))
})
