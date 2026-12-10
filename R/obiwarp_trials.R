# Screening obiwarp settings on a sample of QC files (scripts/try_obiwarp.R),
# when scripts/check_alignment.R finds obiwarp mis-aligning part of the run.
# Scored on the same anchor compounds as the check (R/alignment_check.R).

# IPO's search ranges for obiwarp with distFun "cor_opt"
# (IPO::getDefaultRetGroupStartingParams(); binSize is IPO's profStep). The
# other obiwarp settings stay at the values IPO fixes them to, which are
# xcms's defaults.
OBIWARP_IPO_RANGES <- list(gapInit = c(0, 0.4), gapExtend = c(2.1, 2.7), binSize = c(0.7, 1))
OBIWARP_DEFAULTS <- list(gapInit = 0.3, gapExtend = 2.4, binSize = 1) # xcms, for "cor_opt"
TRIAL_FILES <- 20 # QC files re-aligned per setting
PROBLEM_REGION_MIN_ANCHORS <- 5 # an RT region needs this many anchors to count as a problem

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
    files_bent = if (any(problem)) sum(bent_files(window_bend(rt_raw, rt_new, problem, !in_window), tol)) else NA_integer_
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
  limit <- 100 * max_worse_share
  pass <- function(rows) {
    with(rows, !is.na(spread_median_s) & files_failed == 0 &
      spread_median_s <= peak_width & spread_median_s <= raw$spread_median_s &
      worse_pct <= limit &
      (is.na(window_worse_pct) | window_worse_pct <= limit) &
      (is.na(files_bent) | files_bent == 0))
  }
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
