test_that("to_rgba formats a named color with the given alpha", {
  expect_equal(to_rgba("black", 1), "rgba(0,0,0,1.00)")
  expect_equal(to_rgba("white", 0.3), "rgba(255,255,255,0.30)")
})

test_that("flag_low_feature_counts judges each sample type against its own median", {
  # ltQC far above sQC: a pooled median would flag every sQC.
  counts <- c(100, 120, 80, 500, 520, 480)
  types <- c("sQC", "sQC", "sQC", "ltQC", "ltQC", "ltQC")
  result <- flag_low_feature_counts(counts, types, batches = "B1", fraction = 0.5)
  expect_equal(result$thresholds[["sQC"]], 50)
  expect_equal(result$thresholds[["ltQC"]], 250)
  expect_false(any(result$flagged))
})

test_that("flag_low_feature_counts flags a low file and ignores NA counts", {
  counts <- c(100, 110, 90, 20, NA)
  result <- flag_low_feature_counts(counts, rep("sQC", 5), batches = "B1", fraction = 0.3)
  expect_equal(result$flagged, c(FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(result$thresholds[["sQC"]], 0.3 * 95)
})

test_that("flag_low_feature_counts also checks within each batch, given min_batch files", {
  # Group median 100 (threshold 30), so 250 passes against the group, but
  # B2's own median is 1000 (threshold 300).
  counts <- c(100, 100, 100, 100, 1000, 1000, 250)
  batches <- c("B1", "B1", "B1", "B1", "B2", "B2", "B2")
  types <- rep("sQC", 7)
  expect_equal(
    flag_low_feature_counts(counts, types, batches, fraction = 0.3, min_batch = 3)$flagged,
    c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)
  )
  expect_false(any(flag_low_feature_counts(counts, types, batches, fraction = 0.3, min_batch = 4)$flagged))
})

test_that("flag_low_feature_counts handles no counted files", {
  result <- flag_low_feature_counts(c(NA_real_, NA_real_), c("sQC", "sQC"), "B1")
  expect_equal(result$flagged, c(FALSE, FALSE))
  expect_length(result$thresholds, 0)
})

test_that("peak_ratio_thresholds draws one line per distinct QC threshold", {
  thresholds <- c(Sample = 0.25, sQC = 0.5, ltQC = 0.5)
  expect_equal(peak_ratio_thresholds(thresholds, c("sQC", "ltQC", "sQC")), c("sQC/ltQC failed-injection" = 0.5))
  expect_equal(peak_ratio_thresholds(thresholds, "sQC"), c("sQC failed-injection" = 0.5))
  expect_equal(
    peak_ratio_thresholds(c(Sample = 0.25, sQC = 0.5, ltQC = 0.4), c("sQC", "ltQC")),
    c("sQC failed-injection" = 0.5, "ltQC failed-injection" = 0.4)
  )
})
