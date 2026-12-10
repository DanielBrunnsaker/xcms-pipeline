test_that("select_signal_files takes spread ltQCs and sQCs, the middle blank and a flagged QC per batch", {
  sheet <- data.frame(
    filepath = sprintf("/data/f%02d.mzML", 1:12),
    sample_label = sprintf("f%02d", 1:12),
    injection_order = 1:12,
    batch = rep(c("B1", "B2"), each = 6),
    sample_type = c("Blank", "ltQC", "sQC", "ltQC", "ltQC", "Blank", "sQC", "ltQC", "Sample", "Sample", "sQC", "Blank"),
    qc_flagged = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  picked <- select_signal_files(sheet, qc_per_batch = 2)
  # B1: ltQCs 2 and 5 (first and last of 2, 4, 5), sQC 3, blank 1 (middle
  # of 1, 6), no flagged QC. B2: its only ltQC (8) is flagged, so no good
  # ltQC; sQCs 7 and 11; 8 as its flagged QC; blank 12.
  expect_equal(picked$injection_order, c(1, 2, 3, 5, 7, 8, 11, 12))
  expect_equal(signal_file_role(picked)[picked$injection_order == 8], "ltQC (flagged)")
})

test_that("summarise_centroids reports the noise floor and cutoff shares", {
  set.seed(1)
  noise_scans <- replicate(50, c(stats::rlnorm(200, log(1000), 0.3), 1e6), simplify = FALSE)
  s <- summarise_centroids(noise_scans, noise = 2000, prefilter_int = 5e5)
  expect_equal(s$n_scans, 50)
  expect_equal(s$centroids_per_scan, 201)
  expect_true(s$noise_mode > 700 && s$noise_mode < 1400)
  expect_true(s$pct_below_noise > 95)
  expect_equal(s$pct_above_prefilter, 100 / 201, tolerance = 1e-6)
})

test_that("summarise_centroids returns NAs for a file without centroids", {
  s <- summarise_centroids(list(), noise = 0, prefilter_int = 0)
  expect_equal(nrow(s), 1)
  expect_true(is.na(s$noise_mode))
  expect_equal(s$n_scans, 0)
})

test_that("summarise_signal_by_batch notes low-signal, high-noise and QC-less batches", {
  files <- data.frame(
    batch = c("B1", "B1", "B1", "B2", "B2", "B2", "B3", "B3", "B3", "B4", "B4", "B1", "B2"),
    sample_type = c(rep(c("sQC", "sQC", "Blank"), 3), "sQC", "Blank", "ltQC", "ltQC"),
    qc_flagged = c(rep(FALSE, 9), TRUE, FALSE, FALSE, FALSE),
    injection_order = c(1:11, 1.5, 4.5),
    median_scan_signal = c(100, 100, 5, 40, 40, 5, 100, 110, 5, 6, 5, 200, 60),
    centroids_per_scan = 1000,
    noise_mode = c(1000, 1000, 900, 1000, 1000, 1000, 1000, 1000, 3000, 950, 1000, 1200, 1100),
    stringsAsFactors = FALSE
  )
  sample_qc <- data.frame(batch = c("B1", "B2", "B2", "B3"), sample_type = "Sample", peak_count = c(5000, 2000, 2200, 5100))
  out <- summarise_signal_by_batch(files, sample_qc)
  expect_equal(out$batch, c("B1", "B2", "B3", "B4"))
  # Each type against its own study median: sQC 100, ltQC 130. The flagged
  # sQC in B4 doesn't count towards it.
  expect_equal(out$sqc_signal_rel, c(1, 0.4, 1.05, NA))
  expect_equal(out$ltqc_signal_rel, c(200, 60, NA, NA) / 130)
  expect_equal(out$ltqc_noise_mode, c(1200, 1100, NA, NA))
  expect_equal(out$flagged_qc_signal_rel, c(NA, NA, NA, 0.06))
  expect_equal(out$flagged_qc_noise_mode, c(NA, NA, NA, 950))
  expect_equal(out$note, c("", "low signal", "high noise", "no usable QC"))
  expect_equal(out$sample_peak_count, c(5000, 2100, 5100, NA))
})
