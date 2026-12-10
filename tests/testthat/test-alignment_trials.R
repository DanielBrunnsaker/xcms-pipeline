# 40 anchors x 10 files. Anchors 1-20 elute at 50-145 s, 21-40 at 160-200 s.
# Before alignment every file agrees. `bend` adds a shift to anchors 21-40
# in files 6-10 only: obiwarp bending those files there.
trial_fixture <- function(bend = 3.5) {
  anchor_rt <- c(seq(50, 145, length.out = 20), seq(160, 200, length.out = 20))
  raw <- matrix(anchor_rt, 40, 10) + matrix(rep(seq(-0.2, 0.2, length.out = 10), each = 40), 40)
  aligned <- matrix(anchor_rt, 40, 10)
  aligned[21:40, 6:10] <- aligned[21:40, 6:10] + bend
  list(anchor_rt = anchor_rt, raw = raw, aligned = aligned)
}

test_that("problem_regions keeps regions with enough anchors and too many made worse", {
  regions <- data.frame(rt_from = c(0, 30, 60, 90), rt_to = c(30, 60, 90, 120), anchors = c(100, 3, 40, 20), worse_pct = c(1, 100, 30, NA))
  out <- problem_regions(regions)
  expect_equal(out$rt_from, 60)
  expect_equal(in_regions(c(10, 65, 89.9, 90, NA), out), c(FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(in_regions(c(10, 65), out[0, ]), c(FALSE, FALSE))
})

test_that("window_bend finds the files obiwarp bends in the window", {
  fx <- trial_fixture()
  in_window <- fx$anchor_rt >= 150
  bend <- window_bend(fx$raw, fx$aligned, in_window, !in_window)
  expect_equal(round(bend[6:10], 1), rep(3.5, 5))
  expect_true(all(abs(bend[1:5]) < 0.01))
  # Five of ten bent: the median sits between the clusters, 1.75 s from each.
  expect_equal(bent_files(bend, tol = 1.6), rep(TRUE, 10))
  expect_equal(bent_files(bend[-(9:10)], tol = 1.6), c(rep(FALSE, 5), rep(TRUE, 3)))
})

test_that("the bend is measured on the problem anchors, not diluted by the rest of the window", {
  fx <- trial_fixture(bend = 0)
  # Only anchors 31-40 are bent; the window also holds anchors 2-30, which
  # alignment left alone and which outnumber them.
  fx$aligned[31:40, 6:10] <- fx$aligned[31:40, 6:10] + 3.5
  in_window <- fx$anchor_rt >= 55
  spread <- anchor_rt_spread(fx$raw, fx$aligned)
  problem <- problem_anchors(spread, in_window, tol = 1.6)
  expect_equal(which(problem), 31:40)
  expect_true(all(abs(window_bend(fx$raw, fx$aligned, in_window, !in_window)[6:10]) < 0.01))
  expect_equal(round(window_bend(fx$raw, fx$aligned, problem, !in_window)[6:10], 1), rep(3.5, 5))
})

test_that("score_alignment: a bent alignment fails in the window, a straight one doesn't", {
  fx <- trial_fixture()
  in_window <- fx$anchor_rt >= 70
  problem <- fx$anchor_rt >= 150
  bent <- score_alignment(fx$raw, fx$aligned, in_window, problem, tol = 1.6)
  expect_equal(bent$window_worse_pct, round(100 * 20 / 36, 1))
  expect_equal(bent$worse_pct, 50)
  expect_equal(bent$problem_spread_s, 3.5)
  expect_equal(bent$files_bent, 10)
  straight <- score_alignment(fx$raw, trial_fixture(bend = 0)$aligned, in_window, problem, tol = 1.6)
  expect_equal(straight$window_worse_pct, 0)
  expect_equal(straight$files_bent, 0)
  expect_equal(straight$problem_spread_s, 0)
  # No window: window columns are NA.
  none <- score_alignment(fx$raw, fx$aligned, rep(FALSE, 40), rep(FALSE, 40), tol = 1.6)
  expect_true(is.na(none$window_worse_pct) && is.na(none$problem_spread_s) && is.na(none$files_bent))
})

test_that("realign_matrix maps raw anchor RTs through a new alignment", {
  rt_raw <- cbind(c(10, 20, NA), c(10, 20, 30))
  raw_scans <- list(0:100, 0:100)
  new_scans <- list(0:100 + 2, NULL)
  out <- realign_matrix(rt_raw, raw_scans, new_scans)
  expect_equal(out[, 1], c(12, 22, NA))
  expect_true(all(is.na(out[, 2])))
})

test_that("obiwarp_trial_settings: default, IPO's corners, other references", {
  out <- obiwarp_trial_settings(5L, c(2L, 9L))
  expect_equal(nrow(out), 11)
  expect_equal(out$setting[1], "default")
  expect_equal(unlist(out[1, c("gapInit", "gapExtend", "binSize")]), c(gapInit = 0.3, gapExtend = 2.4, binSize = 1))
  ipo <- out[grepl("^ipo-", out$setting), ]
  expect_equal(nrow(unique(ipo[, c("gapInit", "gapExtend", "binSize")])), 8)
  expect_equal(range(ipo$gapExtend), c(2.1, 2.7))
  expect_equal(out$reference, c(rep(5L, 9), 2L, 9L))
  expect_equal(nrow(obiwarp_trial_settings(5L)), 9)
})

test_that("pick_alt_references takes non-flagged files of the reference's type at the quarter points", {
  types <- rep(c("sQC", "ltQC", "sample"), length.out = 30)
  flagged <- rep(FALSE, 30)
  flagged[4] <- TRUE
  out <- pick_alt_references(types, 1:30, flagged, reference = 16L)
  expect_true(all(types[out] == "sQC"))
  expect_false(any(out %in% c(4L, 16L)))
  expect_length(out, 2)
  expect_true(out[1] < 16 && out[2] > 16)
  expect_length(pick_alt_references(c("sQC", "ltQC"), 1:2, c(FALSE, FALSE), 1L), 0)
})

test_that("pick_trial_files spreads over the bends, or the run with no window", {
  bend <- c(0, 0.1, 3.5, 0.2, 3.4, 0, 3.6, 0.1, 0, 3.5)
  out <- pick_trial_files(bend, 4, exclude = 1L)
  expect_length(out, 4)
  expect_false(1L %in% out)
  expect_true(any(bend[out] > 3) && any(bend[out] < 1))
  expect_equal(pick_trial_files(rep(NA_real_, 10), 4), c(1L, 4L, 7L, 10L))
  expect_equal(pick_trial_files(bend, 20, exclude = 2L), setdiff(1:10, 2L))
})

test_that("obiwarp_trial_verdict picks a passing IPO corner, else says what's left", {
  row <- function(setting, spread = 0.5, worse = 0, window_worse = 0, bent = 0L, failed = 0L, g = 0.3) {
    data.frame(
      setting = setting, gapInit = g, gapExtend = 2.4, binSize = 1, spread_median_s = spread, spread_q90_s = spread,
      worse_pct = worse, window_worse_pct = window_worse, problem_spread_s = spread, files_bent = bent, files_failed = failed
    )
  }
  base <- rbind(row("no alignment", spread = 1.4), row("current (saved run)", window_worse = 77, bent = 8L))
  bad_default <- row("default", window_worse = 77, bent = 8L)
  fixed <- obiwarp_trial_verdict(rbind(base, bad_default, row("ipo-1", window_worse = 40, bent = 3L), row("ipo-2", g = 0.4), row("ref-1")), peak_width = 3.2)
  expect_match(tail(fixed, 2)[1], "ipo-2 fixes it")
  expect_match(tail(fixed, 1), "alignment = list\\(obiwarp = list\\(gapInit = 0.4, gapExtend = 2.4, binSize = 1\\)\\)")
  only_ref <- obiwarp_trial_verdict(rbind(base, bad_default, row("ipo-1", bent = 2L), row("ref-1")), peak_width = 3.2)
  expect_match(only_ref, "only another reference file fixes it \\(ref-1\\)")
  none <- obiwarp_trial_verdict(rbind(base, bad_default, row("ipo-1", failed = 1L), row("ipo-2", spread = 2)), peak_width = 3.2)
  expect_match(none, "none of these settings fixes it")
  not_reproduced <- obiwarp_trial_verdict(rbind(base, row("default"), row("ipo-1")), peak_width = 3.2)
  expect_match(not_reproduced, "doesn't reproduce step 3's alignment")
  good_base <- rbind(row("no alignment", spread = 1.4), row("current (saved run)"))
  same <- obiwarp_trial_verdict(rbind(good_base, row("default"), row("ipo-1")), peak_width = 3.2)
  expect_match(tail(same, 1), "rerun with more files")
  no_window <- rbind(good_base, row("default"), row("ipo-1"))
  no_window$window_worse_pct <- NA
  expect_match(obiwarp_trial_verdict(no_window, peak_width = 3.2), "nothing to fix")
})

test_that("choose_qc_files prefers enough ltQCs, in injection order", {
  files <- data.frame(
    sample_type = c(rep("ltQC", 12), rep("sQC", 12)), injection_order = c(12:1, 1:12), qc_flagged = FALSE
  )
  out <- choose_qc_files(files)
  expect_equal(out$type, "ltQC")
  expect_equal(out$idx, 12:1)
  files$qc_flagged[1:5] <- TRUE
  expect_equal(choose_qc_files(files)$type, "sQC")
})

test_that("split_anchors alternates by RT into two equal halves", {
  rt <- c(50, 10, 40, 20, 30, 60)
  out <- split_anchors(rt)
  expect_equal(sort(rt[out$fit]), c(10, 30, 50))
  expect_equal(sort(rt[out$score]), c(20, 40, 60))
  expect_false(any(out$fit & out$score))
  expect_equal(sum(out$fit), 3)
  expect_equal(sum(out$score), 3)
})

test_that("peak_group_matrix keeps fit anchors found in most files and not ambiguous", {
  rt <- matrix(100, 4, 10)
  rt[2, 1:2] <- NA # found in 80% of files
  fit <- c(TRUE, TRUE, TRUE, FALSE)
  expect_equal(nrow(peak_group_matrix(rt, fit)), 2)
  expect_equal(nrow(peak_group_matrix(rt, fit, ambiguous = c(0, 0, 0.5, 0))), 1)
})

test_that("passes_alignment allows up to max_bent bent files", {
  rows <- data.frame(
    spread_median_s = c(0.6, 0.6, 2), worse_pct = c(1, 1, 1), window_worse_pct = c(2, 2, 2),
    files_bent = c(2L, 3L, 0L), files_failed = 0L
  )
  expect_equal(passes_alignment(rows, raw_median = 1.2, peak_width = 3.2, max_bent = 2), c(TRUE, FALSE, FALSE))
})

test_that("peakgroups_realign lines up fitted and in-between files with xcms's peakGroups", {
  skip_if_not_installed("xcms")
  set.seed(2)
  scans <- lapply(1:5, function(i) seq(0, 300, by = 0.5))
  truth <- seq(20, 280, length.out = 60)
  late <- (1:5) * 0.5 # file i elutes i * 0.5 s late
  raw <- sapply(1:5, function(i) truth + late[i])
  # Fit on files 1, 3 and 5 using the odd compounds; score files 2 and 4 on the even ones.
  pgm <- raw[c(TRUE, FALSE), c(1, 3, 5)] + rnorm(90, 0, 0.02)
  out <- peakgroups_realign(scans, pgm, c(1L, 3L, 5L), c(2L, 4L), raw[c(FALSE, TRUE), c(2, 4)], span = 0.2)
  expect_lt(max(abs(out$rt_new[, 1] - out$rt_new[, 2])), 0.1)
  expect_type(out$warnings, "character")
})

test_that("peakgroups_verdict: sQC fit first, then ltQC fit, then no alignment", {
  row <- function(setting, fit_on = NA, span = NA, spread = 0.6, worse = 0, window_worse = 0, bent = 0L) {
    data.frame(
      setting = setting, fit_on = fit_on, span = span, spread_median_s = spread, spread_q90_s = spread + 1,
      worse_pct = worse, window_worse_pct = window_worse, problem_spread_s = spread, files_bent = bent, files_failed = 0L
    )
  }
  base <- rbind(row("no alignment", spread = 1.2), row("current (saved run)", "obiwarp", window_worse = 39, bent = 9L))
  bad_sqc <- row("pg-sQC-0.2", "sQC", 0.2, window_worse = 20)
  fixed <- peakgroups_verdict(rbind(base, row("pg-sQC-0.1", "sQC", 0.1, bent = 3L), row("pg-sQC-0.3", "sQC", 0.3, spread = 0.7)), 3.2, 142)
  expect_match(tail(fixed, 1), "peakGroups fixes it. Fitted on the sQCs \\(span 0.3\\)")
  expect_match(fixed[1], "no alignment 1.20 s typical")
  ltqc_only <- peakgroups_verdict(rbind(base, bad_sqc, row("pg-ltQC-0.2", "ltQC", 0.2)), 3.2, 142)
  expect_match(tail(ltqc_only, 1), "but not files adjusted from the sQCs")
  no_sqc <- peakgroups_verdict(rbind(base, row("pg-ltQC-0.2", "ltQC", 0.2)), 3.2, 142)
  expect_match(tail(no_sqc, 1), "couldn't be tested")
  none <- peakgroups_verdict(rbind(base, bad_sqc), 3.2, 142)
  expect_match(tail(none, 1), "no alignment does")
  fine <- base
  fine$window_worse_pct[2] <- 0
  fine$files_bent[2] <- 0L
  expect_match(tail(peakgroups_verdict(rbind(fine, bad_sqc), 3.2, 142), 1), "nothing to fix")
})
