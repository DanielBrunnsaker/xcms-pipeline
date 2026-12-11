injection_fixture <- function() {
  sheet <- data.frame(
    filepath = c("/d/a.mzML", "/d/b.mzML", "/d/c.mzML", "/d/d.mzML", "/d/e.mzML"),
    sample_label = c("B1-S1", "B1-S2", "B1-S3", "B1-sQC1", "B1-S4"),
    injection_order = 1:5,
    batch = "B1",
    sample_type = c("Sample", "Sample", "Sample", "sQC", "Sample"),
    stringsAsFactors = FALSE
  )
  check_injections(sheet, c(1000, 1100, 50, 1050, 990))
}

test_that("qc_flags reads NULL and NA as FALSE", {
  expect_equal(qc_flags(NULL, 3), c(FALSE, FALSE, FALSE))
  expect_equal(qc_flags(c(TRUE, NA, FALSE), 3), c(TRUE, FALSE, FALSE))
})

test_that("spread_indices includes first and last and caps at n", {
  expect_equal(spread_indices(10, 3), c(1, 6, 10))
  expect_equal(spread_indices(2, 5), c(1, 2))
  expect_equal(spread_indices(1, 3), 1)
})

test_that("build_sample_qc works with only the injection check (stop mode)", {
  qc <- build_sample_qc(injection_fixture())
  expect_equal(nrow(qc), 5)
  expect_equal(qc$injection_status[3], "failed")
  expect_match(qc$notes[3], "failed injection")
  expect_true(all(is.na(qc$alignment_status)))
  expect_false(any(qc$in_feature_table))
})

test_that("build_sample_qc joins alignment log and feature counts by filepath", {
  injection <- injection_fixture()
  kept <- injection$filepath[-3] # failed injection excluded before alignment
  log <- data.frame(
    filepath = kept,
    status = c("aligned", "excluded", "reference", "aligned"),
    reason = c(NA, "obiwarp error", NA, NA),
    max_shift_s = c(5, NA, 0, 60),
    shift_flagged = c(FALSE, FALSE, FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  final <- kept[-2] # alignment-failed file dropped
  feature_table <- data.frame(feature = "FT1")
  attr(feature_table, "sample_counts") <- data.frame(n_detected = c(80, 90, 70), n_filled = c(20, 10, 30))

  qc <- build_sample_qc(injection, log, feature_table, final)

  expect_equal(qc$in_feature_table, c(TRUE, FALSE, FALSE, TRUE, TRUE))
  expect_equal(qc$alignment_status, c("aligned", "excluded", NA, "reference", "aligned"))
  expect_match(qc$notes[2], "alignment failed: obiwarp error")
  expect_match(qc$notes[3], "failed injection")
  expect_match(qc$notes[5], "retention-time shift")
  expect_equal(qc$n_detected, c(80, NA, NA, 90, 70))
  expect_equal(qc$pct_filled, c(20, NA, NA, 10, 30))
})

test_that("build_sample_qc keeps every note on a file (flag mode: failed but kept)", {
  injection <- injection_fixture()
  log <- data.frame(
    filepath = injection$filepath, status = "aligned", reason = NA_character_,
    max_shift_s = c(5, 5, 90, 5, 5), shift_flagged = c(FALSE, FALSE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  qc <- build_sample_qc(injection, log)
  expect_match(qc$notes[3], "^failed injection.*; large retention-time shift")
  expect_true(all(is.na(qc$notes[-3])))
})

test_that("build_sample_qc carries the median peak width when given", {
  injection <- injection_fixture()
  expect_true(all(is.na(build_sample_qc(injection)$median_peak_width_s)))
  injection$median_peak_width_s <- c(5.1, 5.3, NA, 5.0, 5.2)
  expect_equal(build_sample_qc(injection)$median_peak_width_s, c(5.1, 5.3, NA, 5.0, 5.2))
})

test_that("median_peak_widths is per file, NA for a file without peaks", {
  cp <- cbind(rtmin = c(10, 20, 30, 40), rtmax = c(14, 26, 33, 50), sample = c(1, 1, 3, 3))
  expect_equal(median_peak_widths(cp, 3), c(5, NA, 6.5))
})

test_that("build_sample_qc notes a non-blank file peakGroups adjusted from its neighbours", {
  injection <- injection_fixture()
  log <- data.frame(
    filepath = injection$filepath, status = c("aligned", "adjusted", "aligned", "aligned", "aligned"),
    reason = NA_character_, max_shift_s = 1, shift_flagged = FALSE, stringsAsFactors = FALSE
  )
  qc <- build_sample_qc(injection, log)
  expect_match(qc$notes[2], "few alignment compounds")
  expect_equal(qc$alignment_status[2], "adjusted")
})

test_that("build_sample_qc doesn't call a failed injection's adjustment 'few alignment compounds'", {
  injection <- injection_fixture() # file 3 failed
  log <- data.frame(
    filepath = injection$filepath, status = c("aligned", "aligned", "adjusted", "aligned", "aligned"),
    reason = NA_character_, max_shift_s = 1, shift_flagged = FALSE, stringsAsFactors = FALSE
  )
  qc <- build_sample_qc(injection, log)
  expect_match(qc$notes[3], "failed injection")
  expect_false(grepl("few alignment compounds", qc$notes[3]))
})
