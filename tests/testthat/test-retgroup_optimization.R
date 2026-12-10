test_that("report_qc_batch_coverage prints no WARNING when every batch has both QC types", {
  sheet <- data.frame(
    batch = c("B1", "B1", "B2", "B2"),
    sample_type = c("sQC", "ltQC", "sQC", "ltQC"),
    qc_flagged = FALSE,
    stringsAsFactors = FALSE
  )
  msgs <- testthat::capture_messages(report_qc_batch_coverage(sheet))
  expect_false(any(grepl("WARNING:", msgs, fixed = TRUE)))
})

test_that("report_qc_batch_coverage flags a batch with no sQC at all", {
  sheet <- data.frame(
    batch = c("B1", "B1", "B2", "B2"),
    sample_type = c("sQC", "ltQC", "ltQC", "ltQC"),
    qc_flagged = FALSE,
    stringsAsFactors = FALSE
  )
  msgs <- testthat::capture_messages(report_qc_batch_coverage(sheet))
  expect_true(any(grepl("WARNING: sQC has no non-flagged files.*B2", msgs)))
})

test_that("report_qc_batch_coverage treats a fully-flagged batch as missing coverage", {
  sheet <- data.frame(
    batch = c("B1", "B1", "B2"),
    sample_type = c("sQC", "ltQC", "sQC"),
    qc_flagged = c(FALSE, FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  msgs <- testthat::capture_messages(report_qc_batch_coverage(sheet))
  expect_true(any(grepl("WARNING: sQC has no non-flagged files.*B2", msgs)))
})

test_that("report_qc_batch_coverage treats a missing qc_flagged column as nothing flagged", {
  sheet <- data.frame(
    batch = c("B1", "B1", "B2", "B2"),
    sample_type = c("sQC", "ltQC", "sQC", "ltQC"),
    stringsAsFactors = FALSE
  )
  msgs <- testthat::capture_messages(report_qc_batch_coverage(sheet))
  expect_false(any(grepl("WARNING:", msgs, fixed = TRUE)))
})

test_that("report_qc_batch_coverage flags both QC types separately when both are incomplete", {
  sheet <- data.frame(
    batch = c("B1", "B2"),
    sample_type = c("sQC", "ltQC"),
    qc_flagged = FALSE,
    stringsAsFactors = FALSE
  )
  msgs <- testthat::capture_messages(report_qc_batch_coverage(sheet))
  expect_true(any(grepl("WARNING: sQC has no non-flagged files.*B2", msgs)))
  expect_true(any(grepl("WARNING: ltQC has no non-flagged files.*B1", msgs)))
})

test_that("select_retgroup_qc_idx picks ltQC automatically when there are enough", {
  types <- c("sQC", "sQC", "ltQC", "ltQC")
  result <- select_retgroup_qc_idx(types, min_qc = 2)
  expect_equal(result$type, "ltQC")
  expect_false(result$forced)
  expect_equal(result$idx, c(3, 4))
})

test_that("select_retgroup_qc_idx falls back to sQC automatically when ltQC is insufficient", {
  types <- c("sQC", "sQC", "ltQC")
  result <- select_retgroup_qc_idx(types, min_qc = 2)
  expect_equal(result$type, "sQC")
  expect_false(result$forced)
  expect_equal(result$idx, c(1, 2))
})

test_that("select_retgroup_qc_idx returns NULL rather than tuning on study samples", {
  types <- c("sQC", "ltQC", "Sample", "Sample", "Sample", "Blank")
  expect_null(select_retgroup_qc_idx(types, min_qc = 2))
})

test_that("select_retgroup_qc_idx excludes qc_flagged rows before counting", {
  types <- c("sQC", "sQC", "ltQC", "ltQC")
  flagged <- c(FALSE, FALSE, TRUE, FALSE)
  result <- select_retgroup_qc_idx(types, qc_flagged = flagged, min_qc = 2)
  # Only 1 non-flagged ltQC left (below min_qc) -> falls back to sQC.
  expect_equal(result$type, "sQC")
  expect_equal(result$idx, c(1, 2))
})

test_that("select_retgroup_qc_idx honors a forced qc_type even when the automatic pick would differ", {
  types <- c("sQC", "sQC", "sQC", "ltQC", "ltQC")
  result <- select_retgroup_qc_idx(types, qc_type = "sQC", min_qc = 2)
  expect_equal(result$type, "sQC")
  expect_true(result$forced)
  expect_equal(result$idx, c(1, 2, 3))
})

test_that("select_retgroup_qc_idx forced qc_type is case-insensitive", {
  types <- c("sQC", "sQC", "ltQC", "ltQC")
  result <- select_retgroup_qc_idx(types, qc_type = "SQC", min_qc = 2)
  expect_equal(result$type, "sQC")
  expect_true(result$forced)
})

test_that("select_retgroup_qc_idx falls back to the automatic pick if the forced qc_type is short", {
  types <- c("sQC", "ltQC", "ltQC", "ltQC")
  result <- select_retgroup_qc_idx(types, qc_type = "sQC", min_qc = 2)
  expect_equal(result$type, "ltQC")
  expect_false(result$forced)
})

test_that("select_retgroup_qc_idx errors on an unrecognized forced qc_type", {
  types <- c("sQC", "sQC")
  expect_error(select_retgroup_qc_idx(types, qc_type = "blank", min_qc = 2), 'must be "sQC" or "ltQC"')
})

test_that("select_retgroup_qc_idx caps at n_per_batch, spread across injection_order", {
  types <- rep("sQC", 10)
  batches <- rep("B1", 10)
  order <- 1:10
  result <- select_retgroup_qc_idx(types, batches, order, min_qc = 2, n_per_batch = 4)
  expect_equal(result$idx, c(1, 4, 7, 10))
})

test_that("select_retgroup_qc_idx keeps every file in a batch smaller than n_per_batch", {
  types <- rep("sQC", 3)
  batches <- rep("B1", 3)
  order <- 1:3
  result <- select_retgroup_qc_idx(types, batches, order, min_qc = 2, n_per_batch = 5)
  expect_equal(result$idx, c(1, 2, 3))
})

test_that("select_retgroup_qc_idx subsamples each batch independently, representing every batch", {
  types <- rep("sQC", 20)
  batches <- rep(c("B1", "B2"), each = 10)
  order <- 1:20
  result <- select_retgroup_qc_idx(types, batches, order, min_qc = 2, n_per_batch = 3)
  # 3 from each batch's own timeline (round(seq(1, 10, length.out = 3)) ==
  # c(1, 6, 10) -- R's round-half-to-even rounds 5.5 up to 6), not 3 total
  # across the whole group.
  expect_equal(result$idx, c(1, 6, 10, 11, 16, 20))
  expect_true(all(c("B1", "B2") %in% batches[result$idx]))
})

test_that("select_retgroup_qc_idx subsampling ignores rows excluded by qc_flagged/type before spreading", {
  types <- c("sQC", "sQC", "sQC", "sQC", "ltQC")
  batches <- rep("B1", 5)
  order <- 1:5
  flagged <- c(FALSE, TRUE, FALSE, FALSE, FALSE)
  # Non-flagged sQC rows are 1, 3, 4 -- spread of those 3 at n_per_batch=2
  # should pick the first and last of that subset, not raw positions 1/2.
  result <- select_retgroup_qc_idx(types, batches, order, qc_flagged = flagged, min_qc = 2, n_per_batch = 2)
  expect_equal(result$idx, c(1, 4))
})

test_that("peak_fingerprint changes when peaks change and has one row per sample", {
  cp <- cbind(mz = c(100, 200, 300), rt = c(10, 20, 30), into = c(1, 2, 3), maxo = 1, sample = c(1, 1, 2))
  fp <- peak_fingerprint(cp)
  expect_equal(nrow(fp), 2)
  expect_equal(unname(fp[, "n"]), c(2, 1))
  cp2 <- cp
  cp2[1, "into"] <- 1.5
  expect_false(identical(fp, peak_fingerprint(cp2)))
})

test_that("retgroup_start_ranges scales bw to the peak width", {
  expect_equal(retgroup_start_ranges(6.2), list(bw = c(3.1, 12.4), mzwid = c(0.005, 0.015)))
})

test_that("retgroup_history_table has one row per round and marks the returned one", {
  round_of <- function(bw_range, mz_range, bw, mz, good, bad, rcs) {
    list(
      params = list(to_optimize = list(bw = bw_range, mzwid = mz_range)),
      best_settings = list(bw = bw, mzwid = mz, minfrac = 0.8),
      target_value = list(good_groups = good, bad_groups = bad, GS = good^2 / bad, RCS = rcs)
    )
  }
  result <- list(
    round_of(c(22, 38), c(0.015, 0.035), 22, 0.015, 10, 100, 5),
    round_of(c(14, 30), c(0.007, 0.023), 14, 0.007, 8, 120, 6)
  )
  result$best_settings <- result[[1]]$best_settings
  out <- retgroup_history_table(result)
  expect_equal(out$round, 1:2)
  expect_equal(out$bw_from, c(22, 14))
  expect_equal(out$GS, c(1, 64 / 120))
  expect_equal(out$returned, c(TRUE, FALSE))
})
