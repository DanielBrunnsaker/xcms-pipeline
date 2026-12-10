# Screening alignment settings and methods (scripts/try_obiwarp.R,
# scripts/try_peakgroups.R) when scripts/check_alignment.R finds obiwarp
# mis-aligning part of the run. Scored on the same anchor compounds as the
# check (R/alignment_check.R).

# IPO's search ranges for obiwarp with distFun "cor_opt"
# (IPO::getDefaultRetGroupStartingParams(); binSize is IPO's profStep). The
# other obiwarp settings stay at the values IPO fixes them to, which are
# xcms's defaults.
OBIWARP_IPO_RANGES <- list(gapInit = c(0, 0.4), gapExtend = c(2.1, 2.7), binSize = c(0.7, 1))
OBIWARP_DEFAULTS <- list(gapInit = 0.3, gapExtend = 2.4, binSize = 1) # xcms, for "cor_opt"
TRIAL_FILES <- 20 # QC files re-aligned per obiwarp setting
PROBLEM_REGION_MIN_ANCHORS <- 5 # an RT region needs this many anchors to count as a problem
# peakGroups: loess span, IPO's range for it ("loess" retcor), with xcms's
# default (0.2) in the middle; and xcms's minFraction default.
PEAKGROUPS_SPANS <- c(0.1, 0.2, 0.3)
PEAKGROUPS_MIN_FRACTION <- 0.9

#' What the alignment screens share, from step 3's saved data: the QC files
#' (choose_qc_files()), the anchors with their RTs before and after
#' alignment, and the problem window with its problem anchors.
#'
#' @param xdata Step 3's saved XCMSnExp (aligned, with features).
#' @param files Sample-sheet rows, one per file in `xdata`.
#' @return list(skip = reason) if there's too little to judge. Otherwise:
#'   qc, peak_width, tol; per anchor: anchor_mz, anchor_feature_rt (the
#'   feature's RT, for lookups), anchor_rt (median aligned RT over the QC
#'   files), spread, in_window, problem; rt_raw, rt_aligned (anchors x QC
#'   files); window; scans_raw, scans_adjusted (scan times per file in
#'   `xdata`).
alignment_screen_setup <- function(xdata, files) {
  qc <- choose_qc_files(files)
  if (length(qc$idx) < 3) {
    return(list(skip = sprintf("Fewer than 3 usable QC files (%s); skipped.", qc$type)))
  }
  cp <- xcms::chromPeaks(xdata)
  detected <- !xcms::chromPeakData(xdata)$is_filled
  fd <- xcms::featureDefinitions(xdata)
  peak_feature <- rep(NA_integer_, nrow(cp))
  peak_feature[unlist(fd$peakidx)] <- rep(seq_len(nrow(fd)), lengths(fd$peakidx))
  qc_pos <- match(cp[, "sample"], qc$idx)
  in_qc <- detected & !is.na(qc_pos)
  peak_width <- stats::median(cp[in_qc, "rtmax"] - cp[in_qc, "rtmin"])
  tol <- ALIGN_TOL_PEAK_WIDTHS * peak_width
  in_qc_feature <- in_qc & !is.na(peak_feature)
  detected_files <- lapply(
    split(qc_pos[in_qc_feature], factor(peak_feature[in_qc_feature], levels = seq_len(nrow(fd)))),
    unique
  )
  qc_peaks <- data.frame(file = qc_pos[in_qc], mz = cp[in_qc, "mz"], rt = cp[in_qc, "rt"], into = cp[in_qc, "into"])
  scans_adjusted <- xcms::rtime(xdata, adjusted = TRUE, bySample = TRUE)
  scans_raw <- xcms::rtime(xdata, adjusted = FALSE, bySample = TRUE)
  a <- qc_anchor_rts(fd, detected_files, qc_peaks, qc$idx, scans_adjusted, scans_raw)
  if (length(a$anchors) < MIN_ANCHORS) {
    return(list(skip = sprintf("Fewer than %d anchors: too few to judge alignment; skipped.", MIN_ANCHORS)))
  }
  spread <- anchor_rt_spread(a$rt_raw, a$rt_aligned)
  anchor_rt <- apply(a$rt_aligned, 1, stats::median, na.rm = TRUE)
  window <- problem_regions(spread_by_rt_region(anchor_rt, spread, tol))
  in_window <- in_regions(anchor_rt, window)
  list(
    qc = qc, peak_width = peak_width, tol = tol,
    anchor_mz = fd$mzmed[a$anchors], anchor_feature_rt = fd$rtmed[a$anchors], anchor_rt = anchor_rt,
    spread = spread, in_window = in_window, problem = problem_anchors(spread, in_window, tol),
    rt_raw = a$rt_raw, rt_aligned = a$rt_aligned, window = window,
    scans_raw = scans_raw, scans_adjusted = scans_adjusted
  )
}

#' The anchors' raw RTs in other files (e.g. the sQCs), looked up as in
#' the QC files, and each anchor's ambiguous share there.
#'
#' @param setup alignment_screen_setup().
#' @param file_idx The files' indices in `xdata`.
#' @return list(rt_raw: anchors x files; ambiguous: per anchor).
anchor_rts_in <- function(xdata, setup, file_idx) {
  cp <- xcms::chromPeaks(xdata)
  detected <- !xcms::chromPeakData(xdata)$is_filled
  pos <- match(cp[, "sample"], file_idx)
  keep <- detected & !is.na(pos)
  peaks <- data.frame(file = pos[keep], mz = cp[keep, "mz"], rt = cp[keep, "rt"], into = cp[keep, "into"])
  hits <- match_anchor_peaks(setup$anchor_mz, setup$anchor_feature_rt, peaks, length(file_idx))
  found <- which(!is.na(hits))
  raw <- matrix(NA_real_, nrow(hits), ncol(hits))
  raw[found] <- unadjust_rt(peaks$rt[hits[found]], file_idx[peaks$file[hits[found]]], setup$scans_adjusted, setup$scans_raw)
  list(rt_raw = raw, ambiguous = ambiguous_share(hits))
}

#' The RT regions (spread_by_rt_region()) where alignment spread more than
#' `max_share` of the anchors further: the problem window.
#'
#' @param regions spread_by_rt_region().
problem_regions <- function(regions, max_share = ALIGN_MAX_WORSE_ANCHOR_SHARE,
                            min_anchors = PROBLEM_REGION_MIN_ANCHORS) {
  bad <- !is.na(regions$worse_pct) & regions$worse_pct > 100 * max_share & regions$anchors >= min_anchors
  regions[bad, , drop = FALSE]
}

#' Whether each retention time falls in one of `regions` (rt_from, rt_to).
in_regions <- function(rt, regions) {
  out <- rep(FALSE, length(rt))
  for (i in seq_len(nrow(regions))) {
    out <- out | (!is.na(rt) & rt >= regions$rt_from[i] & rt < regions$rt_to[i])
  }
  out
}

#' The problem anchors: those in the window that the saved alignment spread
#' more than `tol` further than before alignment. A fixed set, so every
#' trial setting is judged on the same compounds. The window's other
#' anchors would dilute a bend that covers only part of it.
#'
#' @param spread anchor_rt_spread() of the saved alignment.
#' @param in_window Logical per anchor.
problem_anchors <- function(spread, in_window, tol) {
  in_window & !is.na(spread$aligned_s) & spread$aligned_s > spread$raw_s + tol
}

#' Per file, how much further alignment shifts its `inside` anchors than
#' its `outside` ones: the local bend obiwarp puts in that file. Anchors
#' whose RTs agree before alignment need little bend.
#'
#' @param rt_raw,rt_new Matrices, anchors x files (NA = not found).
#' @param inside,outside Logical per anchor: the problem anchors, and the
#'   anchors outside the window.
#' @return Seconds per file (NA: no anchors found inside or outside).
window_bend <- function(rt_raw, rt_new, inside, outside) {
  med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  shift <- rt_new - rt_raw
  apply(shift, 2, function(s) med(s[inside]) - med(s[outside]))
}

#' Files whose bend differs from the typical file's by more than `tol`.
bent_files <- function(bend, tol) {
  !is.na(bend) & abs(bend - stats::median(bend, na.rm = TRUE)) > tol
}

#' Number of bent files (NA if no file's bend could be measured).
count_bent <- function(bend, tol) {
  if (all(is.na(bend))) NA_integer_ else sum(bent_files(bend, tol))
}

#' Map each file's raw anchor RTs through a new alignment.
#'
#' @param rt_raw Matrix, anchors x files.
#' @param raw_scans,new_scans Lists, one per column: the file's scan times
#'   before and after the new alignment (NULL in `new_scans`: the file
#'   wasn't aligned; its column stays NA).
realign_matrix <- function(rt_raw, raw_scans, new_scans) {
  out <- matrix(NA_real_, nrow(rt_raw), ncol(rt_raw))
  for (j in seq_len(ncol(rt_raw))) {
    found <- !is.na(rt_raw[, j])
    if (is.null(new_scans[[j]]) || !any(found)) next
    out[found, j] <- stats::approx(raw_scans[[j]], new_scans[[j]], xout = rt_raw[found, j], rule = 2, ties = mean)$y
  }
  out
}

#' Score one alignment of the trial files on the anchors: the spread of
#' each anchor over the files (central 90%), the share of anchors it spread
#' more than `tol` further than before alignment (overall and in the
#' window), the problem anchors' spread, and the files it bends there.
#'
#' @param rt_raw,rt_new Matrices, anchors x trial files.
#' @param in_window,problem Logical per anchor (all FALSE: no window).
#' @param tol Tolerated growth (s).
score_alignment <- function(rt_raw, rt_new, in_window, problem, tol) {
  spread <- anchor_rt_spread(rt_raw, rt_new)
  worse <- spread$aligned_s > spread$raw_s + tol
  med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  pct <- function(x) if (all(is.na(x))) NA_real_ else round(100 * mean(x, na.rm = TRUE), 1)
  has_window <- any(in_window)
  data.frame(
    spread_median_s = round(med(spread$aligned_s), 2),
    spread_q90_s = round(stats::quantile(spread$aligned_s, 0.9, na.rm = TRUE, names = FALSE), 2),
    worse_pct = pct(worse),
    window_worse_pct = if (has_window) pct(worse[in_window]) else NA_real_,
    problem_spread_s = if (any(problem)) round(med(spread$aligned_s[problem]), 2) else NA_real_,
    files_bent = count_bent(if (any(problem)) window_bend(rt_raw, rt_new, problem, !in_window) else NA_real_, tol)
  )
}

#' The settings to try: xcms's defaults, the corners of IPO's ranges, and
#' xcms's defaults against each other reference file.
#'
#' @param reference Index of the reference file the run used.
#' @param alt_references Indices of other reference files to try.
#' @return data.frame(setting, reference, gapInit, gapExtend, binSize).
obiwarp_trial_settings <- function(reference, alt_references = integer(0),
                                   ranges = OBIWARP_IPO_RANGES, defaults = OBIWARP_DEFAULTS) {
  corners <- expand.grid(ranges)
  rbind(
    data.frame(setting = "default", reference = reference, as.data.frame(defaults)),
    data.frame(setting = sprintf("ipo-%d", seq_len(nrow(corners))), reference = reference, corners),
    if (length(alt_references) > 0) {
      data.frame(setting = sprintf("ref-%d", seq_along(alt_references)), reference = alt_references, as.data.frame(defaults))
    }
  )
}

#' Other reference files to try: non-flagged files of the reference's own
#' type nearest the 25% and 75% points of the run (by injection order).
#'
#' @param sample_types,injection_order,qc_flagged One value per file.
#' @param reference Index of the reference file the run used.
pick_alt_references <- function(sample_types, injection_order, qc_flagged, reference, probs = c(0.25, 0.75)) {
  pool <- setdiff(which(sample_types == sample_types[reference] & !qc_flagged), reference)
  if (length(pool) == 0) {
    return(integer(0))
  }
  targets <- stats::quantile(injection_order[pool], probs, names = FALSE)
  unique(vapply(targets, function(t) pool[which.min(abs(injection_order[pool] - t))], integer(1)))
}

#' The QC files to re-align: `n` of them, evenly spaced over the range of
#' their bend in the window, so both well- and mis-aligned files are in
#' (with no window: evenly spaced over the run; files are in injection
#' order).
#'
#' @param bend Per QC file (window_bend(); all NA: no window).
#' @param exclude QC files not to use (reference files).
#' @return Sorted indices into `bend`.
pick_trial_files <- function(bend, n, exclude = integer(0)) {
  pool <- setdiff(seq_along(bend), exclude)
  if (length(pool) <= n) {
    return(pool)
  }
  ranked <- if (all(is.na(bend[pool]))) pool else pool[order(bend[pool])]
  sort(ranked[unique(round(seq(1, length(ranked), length.out = n)))])
}

#' Whether each scored alignment (score_alignment() rows plus
#' files_failed) is good enough: no file failed, the typical spread is
#' within a peak width and no larger than without alignment, at most
#' `max_worse_share` of the anchors (overall and in the window) got spread
#' further, and at most `max_bent` files are bent.
#'
#' @param raw_median The typical spread without alignment (s).
#' @param peak_width Median peak width (s).
passes_alignment <- function(rows, raw_median, peak_width, max_bent = 0,
                             max_worse_share = ALIGN_MAX_WORSE_ANCHOR_SHARE) {
  limit <- 100 * max_worse_share
  with(rows, !is.na(spread_median_s) & files_failed == 0 &
    spread_median_s <= peak_width & spread_median_s <= raw_median &
    worse_pct <= limit &
    (is.na(window_worse_pct) | window_worse_pct <= limit) &
    (is.na(files_bent) | files_bent <= max_bent))
}

#' Verdict over the trial scores. A setting passes if no file failed and,
#' on the trial files: the typical spread is within a peak width and no
#' larger than without alignment, at most `max_worse_share` of the anchors
#' (overall and in the window) got spread further, and no file is bent.
#'
#' @param scores One row per setting: "no alignment", "current (saved run)"
#'   and obiwarp_trial_settings()'s rows, with score_alignment()'s columns
#'   and files_failed.
#' @param peak_width Median peak width (s).
#' @return Report lines; the last starts with "VERDICT:".
obiwarp_trial_verdict <- function(scores, peak_width, max_worse_share = ALIGN_MAX_WORSE_ANCHOR_SHARE) {
  raw <- scores[scores$setting == "no alignment", , drop = FALSE]
  pass <- function(rows) passes_alignment(rows, raw$spread_median_s, peak_width, max_worse_share = max_worse_share)
  trials <- scores[!scores$setting %in% c("no alignment", "current (saved run)"), , drop = FALSE]
  passes <- pass(trials)
  passing <- trials[passes, , drop = FALSE]
  settings_line <- function(row) {
    sprintf("gapInit = %g, gapExtend = %g, binSize = %g", row$gapInit, row$gapExtend, row$binSize)
  }

  if (passes[trials$setting == "default"] && all(is.na(scores$window_worse_pct))) {
    return("VERDICT: xcms's defaults pass and there's no problem window; nothing to fix.")
  }
  if (passes[trials$setting == "default"]) {
    if (!pass(scores[scores$setting == "current (saved run)", , drop = FALSE])) {
      return(paste(
        "VERDICT: inconclusive -- rerunning xcms's defaults passes on files where the saved alignment fails,",
        "so the rerun doesn't reproduce step 3's alignment. Check that step 3 used xcms's defaults and this reference."
      ))
    }
    return(c(
      "- xcms's defaults pass on these files too, so the sample doesn't show the problem the full check found.",
      "VERDICT: inconclusive -- rerun with more files (second argument)."
    ))
  }
  if (nrow(passing) == 0) {
    return("VERDICT: none of these settings fixes it. The next option is a different alignment method (xcms's peakGroups, anchored on QC compounds); discuss before changing anything.")
  }
  same_ref <- passing[grepl("^ipo-", passing$setting), , drop = FALSE]
  if (nrow(same_ref) > 0) {
    best <- same_ref[order(same_ref$spread_q90_s, same_ref$spread_median_s), , drop = FALSE][1, ]
    return(c(
      sprintf("- Passing: %s.", paste(passing$setting, collapse = ", ")),
      sprintf(
        "VERDICT: %s fixes it on these files (%s). Put it in this method's R/instrument_params.R entry, rerun step 3, then confirm on all files with check_alignment.R:",
        best$setting, settings_line(best)
      ),
      sprintf("    alignment = list(obiwarp = list(%s))", settings_line(best))
    ))
  }
  sprintf(
    "VERDICT: only another reference file fixes it (%s). The pipeline picks its reference by rule (run_peak_picking.R's center_sample), so that's a pipeline change to discuss.",
    paste(passing$setting, collapse = ", ")
  )
}

#' The anchors split in two, alternating in RT order: one half to fit an
#' alignment on, the other to score it on, so a method isn't scored on the
#' compounds it was fitted to.
#'
#' @return list(fit, score): logical per anchor.
split_anchors <- function(anchor_rt) {
  rank <- rank(anchor_rt, ties.method = "first")
  list(fit = rank %% 2 == 1, score = rank %% 2 == 0)
}

#' Peak-group matrix for xcms's peakGroups: the fit anchors' raw RTs in the
#' fitted files, keeping anchors found in at least `min_fraction` of them
#' (xcms's minFraction) and, if `ambiguous` is given, not ambiguous there.
#'
#' @param rt_raw Anchors x fitted files.
#' @param fit Logical per anchor.
#' @param ambiguous Per anchor, ambiguous_share() in the fitted files.
peak_group_matrix <- function(rt_raw, fit, ambiguous = NULL, min_fraction = PEAKGROUPS_MIN_FRACTION) {
  keep <- fit & rowMeans(!is.na(rt_raw)) >= min_fraction
  if (!is.null(ambiguous)) keep <- keep & ambiguous <= ANCHOR_MAX_AMBIGUOUS
  rt_raw[keep, , drop = FALSE]
}

#' Align with xcms's peakGroups (loess through the peak groups' RT
#' deviations, do_adjustRtime_peakGroups()) and map the scored files' raw
#' anchor RTs through it. Files outside `subset` are adjusted from the
#' fitted files before and after them (xcms's subsetAdjust "average"), so
#' `scans` must be in injection order.
#'
#' @param scans Raw scan times per file, in injection order.
#' @param pgm peak_group_matrix(): anchors x fitted files, in `subset` order.
#' @param subset Positions in `scans` of the fitted files (integer(): all).
#' @param scored Positions in `scans` of the files to score.
#' @param rt_raw_scored Anchors x scored files: raw RTs.
#' @param span loess span.
#' @return list(rt_new: anchors x scored files; warnings: xcms's, shortened).
peakgroups_realign <- function(scans, pgm, subset, scored, rt_raw_scored, span) {
  warned <- character(0)
  adjusted <- withCallingHandlers(
    suppressMessages(xcms::do_adjustRtime_peakGroups(
      rtime = scans, peakGroupsMatrix = pgm, subset = subset, span = span
    )),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  short <- c(
    "exceed points" = "overcorrection warning", "re-adjusted" = "RT order repaired",
    "Span too small" = "span raised", "reverting to linear" = "too few groups: linear"
  )
  hit <- vapply(names(short), function(k) any(grepl(k, warned, fixed = TRUE)), logical(1))
  list(
    rt_new = realign_matrix(rt_raw_scored, scans[scored], adjusted[scored]),
    warnings = unname(short[hit])
  )
}

#' Verdict over the peakGroups scores, against no alignment and the saved
#' obiwarp alignment. Bent files are allowed up to `max_bent_share` (as
#' check_alignment.R allows for files made worse), since all QC files are
#' scored here.
#'
#' @param scores Rows "no alignment", "current (saved run)" and one per
#'   peakGroups trial (setting "pg-...", fit_on "sQC" or "ltQC", span),
#'   with score_alignment()'s columns and files_failed.
#' @param n_files Number of files scored.
#' @return Report lines; the last starts with "VERDICT:".
peakgroups_verdict <- function(scores, peak_width, n_files, max_bent_share = ALIGN_MAX_WORSE_SHARE) {
  raw <- scores[scores$setting == "no alignment", , drop = FALSE]
  current <- scores[scores$setting == "current (saved run)", , drop = FALSE]
  max_bent <- floor(max_bent_share * n_files)
  pass <- function(rows) passes_alignment(rows, raw$spread_median_s, peak_width, max_bent)
  pg <- scores[grepl("^pg-", scores$setting), , drop = FALSE]
  ok <- pass(pg)
  best_of <- function(rows) rows[order(rows$spread_q90_s, rows$spread_median_s), , drop = FALSE][1, ]
  describe <- function(row) sprintf("%.2f s typical, %.2f s for 90%% of compounds", row$spread_median_s, row$spread_q90_s)
  lines <- sprintf(
    "- Spread of a compound over the files: no alignment %s; obiwarp (saved) %s.",
    describe(raw), describe(current)
  )
  if (pass(current)) {
    return(c(lines, "VERDICT: the saved obiwarp alignment passes on these compounds; nothing to fix."))
  }
  from_sqc <- pg[ok & pg$fit_on == "sQC", , drop = FALSE]
  from_ltqc <- pg[ok & pg$fit_on == "ltQC", , drop = FALSE]
  if (nrow(from_sqc) > 0) {
    best <- best_of(from_sqc)
    return(c(lines, sprintf(
      "VERDICT: peakGroups fixes it. Fitted on the sQCs (span %g), the ltQCs -- adjusted from the sQCs around them, as samples would be -- line up with %s. Switching this method's alignment to peakGroups is a pipeline change: the next step.",
      best$span, describe(best)
    )))
  }
  if (nrow(from_ltqc) > 0) {
    best <- best_of(from_ltqc)
    tested_sqc <- any(pg$fit_on == "sQC")
    return(c(lines, sprintf(
      "VERDICT: peakGroups lines up the files it's fitted on (span %g: %s)%s. It would have to be fitted on every file; discuss.",
      best$span, describe(best),
      if (tested_sqc) ", but not files adjusted from the sQCs around them, as samples would be" else "; with too few sQCs, adjusting samples from them couldn't be tested"
    )))
  }
  if (pass(raw)) {
    return(c(lines, sprintf(
      "VERDICT: peakGroups doesn't pass; no alignment does (%s). The simplest fix is no alignment for this method, a small pipeline change; discuss.",
      describe(raw)
    )))
  }
  c(lines, "VERDICT: neither peakGroups nor no alignment is good enough; discuss.")
}
