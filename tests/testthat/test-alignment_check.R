test_that("close_feature_pairs finds same-m/z features within the RT window", {
  mz <- c(100, 100.0004, 100.1, 200)
  rt <- c(10, 20, 10, 10)
  expect_equal(close_feature_pairs(mz, rt, ppm = 5, rt_window = 15), data.frame(a = 1L, b = 2L))
  expect_equal(nrow(close_feature_pairs(mz, rt, ppm = 5, rt_window = 5)), 0)
  # Order of the input doesn't matter.
  expect_equal(close_feature_pairs(rev(mz), rev(rt), ppm = 5, rt_window = 15), data.frame(a = 4L, b = 3L))
})

test_that("select_anchors keeps common, isolated features", {
  mz <- c(150, 150.0003, 300, 300.0006, 300.0003)
  rt <- c(60, 100, 60, 200, 70)
  n_detected <- c(9, 5, 10, 10, 0)
  # 1 has a common neighbour (2) within 60 s; 2 is too rare; 5 is rare, so
  # it doesn't crowd 3; 4 is 140 s from 3.
  expect_equal(select_anchors(mz, rt, n_detected, n_qc = 10), c(3L, 4L))
})

test_that("match_anchor_peaks takes the most intense peak in each file's window", {
  peaks <- data.frame(
    file = c(1, 1, 2, 3, 3),
    mz = c(200, 200.0005, 200, 200.002, 200.0001),
    rt = c(100, 110, 140, 100, 95),
    into = c(10, 50, 99, 99, 5)
  )
  hits <- match_anchor_peaks(200, 100, peaks, n_files = 3)
  # File 2's peak is 40 s off; file 3's bigger peak is 10 ppm off.
  expect_equal(as.vector(hits), c(2L, NA, 5L))
  expect_equal(as.vector(attr(hits, "candidates")), c(2L, 0L, 1L))
  expect_equal(ambiguous_share(hits), 1 / 3)
})

test_that("the wide lookup measures a batch's m/z offset", {
  # File 2 reads every anchor 10 ppm high: missed by the strict lookup.
  anchor_mz <- c(200, 300, 400)
  peaks <- data.frame(
    file = rep(1:2, each = 3),
    mz = c(anchor_mz, anchor_mz * (1 + 10e-6)),
    rt = rep(c(50, 100, 150), 2),
    into = 1
  )
  strict <- match_anchor_peaks(anchor_mz, c(50, 100, 150), peaks, 2)
  expect_equal(colSums(!is.na(strict)), c(3, 0))
  wide <- match_anchor_peaks(anchor_mz, c(50, 100, 150), peaks, 2, WIDE_PPM, WIDE_RT_WINDOW_S)
  out <- file_wide_offset(wide, peaks, anchor_mz, c(50, 100, 150))
  expect_equal(out$anchors_found_wide, c(3, 3))
  expect_equal(out$mz_offset_ppm, c(0, 10), tolerance = 1e-6)
  expect_equal(out$wide_aligned_offset_s, c(0, 0))
})

test_that("unadjust_rt inverts each file's adjustment", {
  raw <- list(c(0, 10, 20, 30), c(0, 10, 20, 30))
  adjusted <- list(raw[[1]] + 5, raw[[2]])
  expect_equal(unadjust_rt(c(15, 25, 15), c(1, 1, 2), adjusted, raw), c(10, 20, 15))
})

# 30 anchors x 9 QC files (3 batches of 3). Raw: batch C is 10 s late.
alignment_fixture <- function(c_offset_after, jitter_after = 0.2, worse_file = NULL) {
  set.seed(1)
  base <- seq(60, 350, length.out = 30)
  batch <- rep(c("A", "B", "C"), each = 3)
  raw_shift <- ifelse(batch == "C", 10, 0)
  aligned_shift <- ifelse(batch == "C", c_offset_after, 0)
  rt_raw <- outer(base, raw_shift, "+") + matrix(rnorm(270, 0, 0.5), 30)
  rt_aligned <- outer(base, aligned_shift, "+") + matrix(rnorm(270, 0, jitter_after), 30)
  if (!is.null(worse_file)) rt_aligned[, worse_file] <- rt_aligned[, worse_file] + 8
  files <- cbind(batch = batch, injection_order = 1:9, file_rt_deviation(rt_raw, rt_aligned))
  list(spread = anchor_rt_spread(rt_raw, rt_aligned), files = files)
}

finish <- function(fx, peak_width = 3) {
  tol <- 0.5 * peak_width
  fx$files$worse <- fx$files$aligned_dev_s > fx$files$raw_dev_s + tol
  batches <- summarise_alignment_by_batch(fx$files, n_anchors = 30, tol = tol)
  list(batches = batches, verdict = alignment_verdict(fx$spread, fx$files, batches, peak_width))
}

test_that("a well-aligned study gets a no-tuning verdict", {
  out <- finish(alignment_fixture(c_offset_after = 0))
  expect_equal(out$batches$batch, c("A", "B", "C"))
  expect_true(out$batches$raw_offset_s[3] > 8)
  expect_true(all(out$batches$note == ""))
  expect_match(tail(out$verdict, 1), "good enough; no tuning needed")
})

test_that("a batch left offset is reported as under-correction", {
  out <- finish(alignment_fixture(c_offset_after = 4))
  expect_equal(out$batches$note, c("", "", "still offset"))
  expect_match(tail(out$verdict, 1), "needs attention.*1 batch\\(es\\) still offset.*: C")
})

test_that("a batch with few anchors found isn't judged as offset", {
  fx <- alignment_fixture(c_offset_after = 4)
  fx$files$anchors_found[fx$files$batch == "C"] <- 2
  out <- finish(fx)
  expect_equal(out$batches$note, c("", "", "few anchors found"))
  expect_match(out$verdict[1], "1 batch\\(es\\) can't be judged.*\\(C\\)")
  expect_false(grepl("still offset", tail(out$verdict, 1)))
})

test_that("a file alignment made worse is reported as over-warping", {
  out <- finish(alignment_fixture(c_offset_after = 0, worse_file = 2))
  expect_equal(out$batches$files_worse, c(1L, 0L, 0L))
  expect_match(tail(out$verdict, 1), "over-warping")
})

test_that("merged_peak_summary sorts double peaks by what separates them", {
  # Feature 1: two peaks 20 s apart; 2: 33 ppm apart; 3: one peak picked
  # twice; 4: one peak per file.
  out <- merged_peak_summary(
    feature = c(1, 1, 2, 2, 3, 3, 4, 4),
    file = c(1, 1, 1, 1, 2, 2, 1, 2),
    mz = c(150, 150, 300, 300.01, 400, 400, 500, 500),
    rt = c(10, 30, 50, 51, 70, 71, 90, 90),
    into = c(5, 4, 5, 4, 5, 4, 5, 5),
    n_features = 4, peak_width = 4
  )
  expect_equal(out$features_pct, 75)
  expect_equal(out$cells_pct, 60)
  expect_equal(c(out$rt_apart_pct, out$mz_apart_pct, out$picked_twice_pct), c(33.3, 33.3, 33.3))
})

test_that("merged_peak_summary handles no double peaks", {
  out <- merged_peak_summary(1:3, c(1, 1, 1), c(100, 200, 300), c(10, 20, 30), c(1, 1, 1), 3, 4)
  expect_equal(out$features_pct, 0)
  expect_true(is.na(out$median_rt_gap_s))
})

test_that("find_split_pairs finds a compound divided between batches, not isomers", {
  detected <- list(1:15, 16:20, 1:20, 1:20)
  mz <- c(250, 250.0005, 400, 400)
  rt <- c(100, 110, 50, 70)
  pairs <- find_split_pairs(mz, rt, detected, n_qc = 20)
  expect_equal(nrow(pairs), 1)
  expect_equal(c(pairs$feature_a, pairs$feature_b), c(1L, 2L))
  expect_equal(pairs$shared, 0L)

  qc_batch <- rep(c("B1", "B2", "B3", "B4"), each = 5)
  levels <- c("B1", "B2", "B3", "B4")
  expect_equal(describe_batches(detected[[1]], qc_batch, levels), "B1..B3 (3)")
  expect_equal(describe_batches(detected[[2]], qc_batch, levels), "B4")
  expect_equal(describe_batches(integer(0), qc_batch, levels), "none")
})

test_that("bin_width_ppm adds the fixed and m/z-relative parts", {
  expect_equal(bin_width_ppm(0.01, 0, c(100, 1000)), c(100, 10))
  expect_equal(bin_width_ppm(0.001, 5, 100), 15)
})

test_that("alignment that spreads many compounds further fails the verdict", {
  fx <- alignment_fixture(c_offset_after = 0)
  # A third of the compounds end up spread over 6 s more after alignment.
  fx$spread$aligned_s[1:10] <- fx$spread$raw_s[1:10] + 6
  out <- finish(fx)
  expect_match(tail(out$verdict, 1), "spread 33% of compounds .* further")
})

test_that("spread_by_rt_region shows where alignment hurts", {
  spread <- data.frame(raw_s = c(1, 1, 1, 1), aligned_s = c(0.5, 0.5, 4, 1))
  out <- spread_by_rt_region(c(10, 20, 40, 50), spread, tol = 1)
  expect_equal(out$rt_from, c(0, 30))
  expect_equal(out$anchors, c(2, 2))
  expect_equal(out$worse_pct, c(0, 50))
})

test_that("split_pair_rt_gaps tells alignment-made splits from real shifts", {
  # Features 1 and 2: same raw RT, 3.5 s apart after alignment. Features 3
  # and 4: 2 s apart before and after.
  peak_feature <- c(1, 1, 2, 2, 3, 3, 4, 4)
  rt_raw <- c(170, 170, 170, 170, 300, 300, 302, 302)
  rt_aligned <- c(170, 170, 173.5, 173.5, 300, 300, 302, 302)
  out <- split_pair_rt_gaps(c(1, 3), c(2, 4), peak_feature, rt_aligned, rt_raw)
  expect_equal(out$cause, c("alignment", "before alignment"))
  expect_equal(out$rt_gap_aligned_s, c(3.5, 2))
  expect_equal(out$rt_gap_raw_s, c(0, 2))
})

test_that("bw_trials: a narrow bw splits a shifted compound, a wider one rejoins it", {
  skip_if_not_installed("xcms")
  set.seed(4)
  n <- 20
  # Compound A is 2 s later in files 11-20; B is stable.
  peaks <- do.call(rbind, lapply(seq_len(n), function(f) rbind(
    c(mz = 600.4512, rt = 280 + if (f > 10) 2 else 0, sample = f, into = 1e5),
    c(mz = 250.1234, rt = 150 + rnorm(1, 0, 0.05), sample = f, into = 1e5)
  )))
  out <- bw_trials(peaks, n, c(0.25, 2), bin_size = 0.01, bin_ppm = 0, peak_width = 3)
  expect_equal(out$split_pairs, c(1L, 0L))
  expect_equal(out$merged_rt_apart_cells_pct, c(0, 0))
})
