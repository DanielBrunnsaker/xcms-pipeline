test_that("center_sample_index returns an integer (ObiwarpParam's slot type)", {
  types <- c("Sample", "sQC", "Sample", "sQC", "Sample")
  expect_type(suppressMessages(center_sample_index(types, 1:5)), "integer")
  expect_type(suppressMessages(center_sample_index(rep("Sample", 5), 1:5)), "integer")
})

test_that("select_center_sample picks the non-flagged sQC closest to the median injection_order", {
  types <- c("sQC", "sQC", "sQC", "ltQC")
  order <- c(1, 5, 10, 3)
  # median(c(1,5,10,3)) == 4 -- order 5 (idx 2) is closer to 4 than 1 or 10.
  result <- select_center_sample(types, order)
  expect_equal(result$idx, 2)
  expect_equal(result$type, "sQC")
})

test_that("select_center_sample falls back to ltQC when no non-flagged sQC is available", {
  types <- c("sQC", "ltQC", "ltQC")
  flagged <- c(TRUE, FALSE, FALSE)
  order <- c(5, 1, 8)
  # median(c(5,1,8)) == 5 -- order 8 (idx 3) is closer to 5 than order 1 is.
  result <- select_center_sample(types, order, qc_flagged = flagged)
  expect_equal(result$idx, 3)
  expect_equal(result$type, "ltQC")
})

test_that("select_center_sample returns NULL when neither tier has any file", {
  types <- c("Sample", "Sample", "Blank")
  order <- c(1, 2, 3)
  result <- select_center_sample(types, order)
  expect_null(result)
})

test_that("select_center_sample excludes qc_flagged rows before picking", {
  types <- c("sQC", "sQC")
  flagged <- c(TRUE, FALSE)
  order <- c(1, 2)
  result <- select_center_sample(types, order, qc_flagged = flagged)
  expect_equal(result$idx, 2)
})

test_that("select_center_sample uses the WHOLE group's median injection_order, not just the candidate pool's", {
  types <- c("sQC", "sQC", "Sample", "Sample", "Sample")
  order <- c(1, 2, 10, 11, 12)
  # Whole-group median(c(1,2,10,11,12)) == 10 -- sQC idx 2 (order 2) is
  # closer to 10 than idx 1 (order 1). A candidate-only median (median of
  # just the two sQC values, 1.5) would wrongly prefer idx 1 instead.
  result <- select_center_sample(types, order)
  expect_equal(result$idx, 2)
})

test_that("select_center_sample treats a missing qc_flagged as nothing flagged", {
  types <- rep("sQC", 2)
  order <- c(1, 2)
  expect_no_error(result <- select_center_sample(types, order))
  expect_true(result$idx %in% c(1, 2))
})

test_that("flag_alignment_shifts flags only a shift far beyond its batch", {
  log <- data.frame(
    file = sprintf("f%d", 1:9),
    status = c("reference", rep("aligned", 7), "excluded"),
    max_shift_s = c(0, 10, 12, 11, 9, 13, 10, 80, NA),
    stringsAsFactors = FALSE
  )
  out <- flag_alignment_shifts(log)
  expect_equal(which(out$shift_flagged), 8)
  expect_false(out$shift_flagged[1]) # reference
  expect_false(out$shift_flagged[9]) # excluded
})

test_that("flag_alignment_shifts uses each batch's own reference", {
  log <- data.frame(
    status = "aligned",
    max_shift_s = c(5, 6, 5, 6, 50, 60, 55, 58),
    stringsAsFactors = FALSE
  )
  # B2 shifts are 10x B1's but consistent within B2: nothing flagged.
  out <- flag_alignment_shifts(log, batches = rep(c("B1", "B2"), each = 4))
  expect_false(any(out$shift_flagged))
})

test_that("flag_alignment_shifts leaves tiny batches unevaluated", {
  log <- data.frame(status = "aligned", max_shift_s = c(1, 100), stringsAsFactors = FALSE)
  out <- flag_alignment_shifts(log)
  expect_true(all(is.na(out$shift_reference_s)))
  expect_false(any(out$shift_flagged))
})

test_that("check_alignment_failures allows a few failures but stops on many", {
  files <- sprintf("f%02d.mzML", 1:40)
  reasons <- rep("argument of length 0", 40)
  # 2 of 40 = 5%: still bad files, not a systematic problem.
  expect_silent(check_alignment_failures(seq_len(40) <= 2, reasons, files))
  # One failure is always allowed, even in a small group.
  expect_silent(check_alignment_failures(c(TRUE, FALSE, FALSE), reasons[1:3], files[1:3]))
  # 3 of 40 = 7.5%: stops, naming the first failures.
  expect_error(check_alignment_failures(seq_len(40) <= 3, reasons, files), "3 of 40 files.*f01.mzML: argument of length 0")
})

test_that("peakgroups_extra_peaks scales xcms's total count with the files", {
  expect_equal(peakgroups_extra_peaks(4600, 0.1), 460L)
  expect_equal(peakgroups_extra_peaks(3, 0.1), 1L)
})

test_that("files_with_enough_groups: share of peak groups with a peak in the file", {
  pgm <- cbind(a = c(1, 2, 3, 4), b = c(1, NA, NA, NA), c = c(1, 2, NA, 4))
  expect_equal(unname(files_with_enough_groups(pgm, 0.5)), c(TRUE, FALSE, TRUE))
})

test_that("peakgroups_adjusted_rtime fits in injection order, whatever the file order", {
  skip_if_not_installed("xcms")
  scans <- seq(0, 300, by = 0.5)
  shift <- c(0, 1, 2, 3) # by injection
  # Data order: injections 3, 1, 4, 2 (as after combining batches).
  inj <- c(3, 1, 4, 2)
  raw <- lapply(inj, function(i) scans + shift[i])
  compounds <- seq(20, 280, by = 10)
  pgm_inj <- sapply(shift, function(d) compounds + d) # groups x files, injection order
  # Fit injections 1, 2 and 4; injection 3 (data file 1) is adjusted from
  # its neighbours, 2 and 4.
  fitted <- c(2L, 4L, 3L) # data positions of injections 1, 2, 4
  pgm <- pgm_inj[, inj[fitted]]
  adj <- peakgroups_adjusted_rtime(raw, pgm, fitted, inj, span = 0.3)
  centre <- 150
  at <- function(i) adj[[i]][which.min(abs(raw[[i]] - (centre + shift[inj[i]])))]
  aligned <- vapply(seq_along(raw), at, numeric(1))
  expect_lt(diff(range(aligned)), 0.6)
})

test_that("peakgroups_alignment_log: fitted files aligned, others adjusted with the reason", {
  raw <- list(c(0, 1, 2), c(0, 1, 2), c(0, 1, 2))
  adj <- list(c(0.5, 1.5, 2.5), c(0, 1, 2), c(0.1, 1.1, 2.1))
  log <- peakgroups_alignment_log(
    c("/d/a.mzML", "/d/b.mzML", "/d/c.mzML"), raw, adj, fitted = 1L,
    sample_types = c("Sample", "Blank", "Sample"), group_share = c(0.95, NA, 0.3), min_share = 0.5
  )
  expect_equal(log$status, c("aligned", "adjusted", "adjusted"))
  expect_true(is.na(log$reason[1]))
  expect_match(log$reason[2], "^blank")
  expect_match(log$reason[3], "30% of the peak groups")
  expect_equal(log$max_shift_s, c(0.5, 0, 0.1))
  expect_equal(unique(log$method), "peakGroups")
  flagged <- peakgroups_alignment_log(
    c("/d/a.mzML", "/d/b.mzML"), raw[1:2], adj[1:2], fitted = 1L,
    sample_types = c("Sample", "Sample"), group_share = c(0.95, NA), min_share = 0.5, failed = c(FALSE, TRUE)
  )
  expect_match(flagged$reason[2], "^failed injection")
  out <- report_alignment(log)
  expect_true(all(c("shift_reference_s", "shift_flagged") %in% names(out)))
})
