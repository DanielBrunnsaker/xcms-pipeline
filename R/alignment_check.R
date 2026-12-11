# Alignment and grouping diagnostics, for scripts/check_alignment.R.
#
# - Alignment: obiwarp runs with fixed default settings (IPO can't tune it
#   on MRT files; see R/retgroup_optimization.R). This measures on QC files
#   whether alignment brings the same compound to the same retention time
#   across the study, and gives a verdict on whether obiwarp needs tuning.
# - Grouping: whether IPO's tuned peak-density `bw` and `binSize` fit the
#   data: features holding two peaks from one file (too wide), and compounds
#   split into two features by files (too narrow, or drift alignment left).
#
# All functions here are plain R on vectors and data.frames; the script
# extracts them from the saved XCMSnExp.

ANCHOR_PPM <- 5 # m/z tolerance: an anchor's peak in a file, merged/split peaks
ANCHOR_RT_WINDOW_S <- 30 # aligned-RT window for an anchor's peak in a file
ANCHOR_MIN_DETECT <- 0.8 # anchors: detected in at least this share of QC files
ANCHOR_COMPETITOR_DETECT <- 0.1 # a nearby feature this common disqualifies an anchor
ANCHOR_MAX_AMBIGUOUS <- 0.1 # drop anchors with 2+ peaks in the window in more files
WIDE_PPM <- 30 # wide lookup, to tell m/z offsets from RT offsets
WIDE_RT_WINDOW_S <- 60
MZ_OFF_PPM <- 3 # a batch whose anchors are off by more is noted "m/z off"
ALIGN_TOL_PEAK_WIDTHS <- 0.5 # tolerated residual offset, in median peak widths
ALIGN_MAX_WORSE_SHARE <- 0.02 # QC files alignment may make worse before "tune"
ALIGN_MAX_WORSE_ANCHOR_SHARE <- 0.05 # anchors alignment may spread further before "tune"
RT_REGION_S <- 30 # width of the RT regions in the per-region view
BW_TRIAL_FACTORS <- c(0.1, 0.2, 0.35, 0.5, 0.75, 1) # bw values to try, x median peak width
MIN_ANCHORS <- 20

#' Pairs of features with the same m/z (within `ppm`) and retention times
#' within `rt_window` of each other.
#'
#' @param mz,rt Per feature.
#' @return data.frame(a, b): indices into `mz`, a != b, each pair once.
close_feature_pairs <- function(mz, rt, ppm, rt_window) {
  o <- order(mz)
  mz_sorted <- mz[o]
  last <- findInterval(mz_sorted * (1 + ppm * 1e-6), mz_sorted)
  n_after <- pmax(last - seq_along(mz_sorted), 0L)
  a <- rep(seq_along(mz_sorted), n_after)
  b <- a + sequence(n_after)
  keep <- abs(rt[o][a] - rt[o][b]) <= rt_window
  data.frame(a = o[a[keep]], b = o[b[keep]])
}

#' Anchor compounds for the alignment check: features detected in at least
#' `min_detect` of the QC files, with no common feature (detected in at
#' least `competitor_detect` of them) within `ppm` and twice `rt_window`. So
#' the most intense peak in an anchor's window in a QC file is that
#' compound, even in a batch the grouping didn't put in the feature.
#'
#' @param mz,rt Per feature (`featureDefinitions()` mzmed, rtmed).
#' @param n_detected Per feature, the number of QC files it was detected in.
#' @param n_qc Number of QC files.
#' @return Feature indices.
select_anchors <- function(mz, rt, n_detected, n_qc, min_detect = ANCHOR_MIN_DETECT,
                           competitor_detect = ANCHOR_COMPETITOR_DETECT,
                           ppm = ANCHOR_PPM, rt_window = ANCHOR_RT_WINDOW_S) {
  common <- which(n_detected >= competitor_detect * n_qc)
  pairs <- close_feature_pairs(mz[common], rt[common], ppm, 2 * rt_window)
  crowded <- common[unique(c(pairs$a, pairs$b))]
  setdiff(which(n_detected >= min_detect * n_qc), crowded)
}

#' Each anchor's peak in each file: the most intense detected peak within
#' `ppm` and `rt_window` (aligned RT) of the anchor, whatever feature the
#' grouping put it in.
#'
#' @param anchor_mz,anchor_rt Per anchor.
#' @param peaks data.frame(file, mz, rt, into): detected peaks, `file` in
#'   1..n_files.
#' @param n_files Number of files.
#' @return Integer matrix, anchors x files, of row indices into `peaks` (NA
#'   = no peak), with attribute "candidates": the number of peaks in each
#'   window (2+ = ambiguous: two compounds, or one the grouping merged).
match_anchor_peaks <- function(anchor_mz, anchor_rt, peaks, n_files,
                               ppm = ANCHOR_PPM, rt_window = ANCHOR_RT_WINDOW_S) {
  result <- matrix(NA_integer_, length(anchor_mz), n_files)
  candidates <- matrix(0L, length(anchor_mz), n_files)
  o <- order(peaks$mz)
  mz_sorted <- peaks$mz[o]
  first <- findInterval(anchor_mz * (1 - ppm * 1e-6), mz_sorted, left.open = TRUE) + 1L
  last <- findInterval(anchor_mz * (1 + ppm * 1e-6), mz_sorted)
  n <- pmax(last - first + 1L, 0L)
  anchor <- rep(seq_along(anchor_mz), n)
  idx <- o[rep(first, n) + sequence(n) - 1L]
  keep <- abs(peaks$rt[idx] - anchor_rt[anchor]) <= rt_window
  anchor <- anchor[keep]
  idx <- idx[keep]
  # Most intense first, then the first of each anchor x file.
  ord <- order(anchor, peaks$file[idx], -peaks$into[idx])
  anchor <- anchor[ord]
  idx <- idx[ord]
  cell <- cbind(anchor, peaks$file[idx])
  best <- !duplicated(cell)
  result[cell[best, , drop = FALSE]] <- idx[best]
  counts <- tabulate((cell[, 2] - 1L) * length(anchor_mz) + cell[, 1], length(candidates))
  candidates[] <- counts
  attr(result, "candidates") <- candidates
  result
}

#' Share of files where an anchor's window holds 2+ peaks.
#'
#' @param hits `match_anchor_peaks()`.
ambiguous_share <- function(hits) {
  rowMeans(attr(hits, "candidates") >= 2)
}

#' Per file, from a wide lookup: how far the anchors' peaks sit from the
#' anchors' own m/z (ppm) and aligned RT (s), as medians. A batch whose
#' anchors are missing from the strict lookup but found here is off in m/z
#' (mass calibration) or in RT (alignment).
#'
#' @param hits `match_anchor_peaks()` with WIDE_PPM and WIDE_RT_WINDOW_S.
#' @param peaks The same `peaks`.
#' @param anchor_mz,anchor_rt Per anchor.
file_wide_offset <- function(hits, peaks, anchor_mz, anchor_rt) {
  per_file <- function(m) apply(m, 2, function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE))
  mz <- matrix(peaks$mz[hits], nrow(hits))
  rt <- matrix(peaks$rt[hits], nrow(hits))
  data.frame(
    anchors_found_wide = colSums(!is.na(hits)),
    mz_offset_ppm = per_file(1e6 * (mz - anchor_mz) / anchor_mz),
    wide_aligned_offset_s = per_file(rt - anchor_rt)
  )
}

#' Raw retention times of peaks from their aligned ones: per file, the
#' spectrum-level adjustment inverted (xcms adjusts peaks by interpolating
#' it the other way).
#'
#' @param rt Aligned peak retention times.
#' @param file File index per peak.
#' @param adjusted,raw Per-file lists of spectrum retention times, aligned
#'   and raw (`xcms::rtime(bySample = TRUE)`).
unadjust_rt <- function(rt, file, adjusted, raw) {
  out <- rep(NA_real_, length(rt))
  for (f in unique(file)) {
    i <- which(file == f)
    out[i] <- stats::approx(adjusted[[f]], raw[[f]], xout = rt[i], rule = 2, ties = mean)$y
  }
  out
}

#' The QC files the checks use: non-flagged ltQCs if there are at least
#' `min_files`, else sQCs, else whichever type has more.
#'
#' @param files Sample-sheet rows, one per file in the data.
#' @return list(type; idx: their indices, in injection order; n_usable: per type).
choose_qc_files <- function(files, min_files = 10) {
  usable <- function(type) which(files$sample_type %in% type & !files$qc_flagged)
  n_usable <- c(ltQC = length(usable("ltQC")), sQC = length(usable("sQC")))
  type <- if (n_usable[["ltQC"]] >= min_files) {
    "ltQC"
  } else if (n_usable[["sQC"]] >= min_files) {
    "sQC"
  } else {
    names(which.max(n_usable))
  }
  idx <- usable(type)
  list(type = type, idx = idx[order(files$injection_order[idx])], n_usable = n_usable)
}

#' Anchor compounds (select_anchors(), minus ambiguous ones) and their
#' retention time in each QC file, after and before alignment.
#'
#' @param fd featureDefinitions().
#' @param detected_files Per feature, the QC files (1..n_qc) with a detected peak.
#' @param qc_peaks data.frame(file = 1..n_qc, mz, rt (aligned), into): the
#'   QC files' detected peaks.
#' @param qc_idx The QC files' indices in the data.
#' @param rt_adjusted,rt_raw Per file in the data, its scan times after and
#'   before alignment.
#' @return list(anchors: feature indices; n_ambiguous; hits: anchors x QC
#'   files, row in `qc_peaks`; rt_aligned, rt_raw: anchors x QC files).
qc_anchor_rts <- function(fd, detected_files, qc_peaks, qc_idx, rt_adjusted, rt_raw) {
  n_qc <- length(qc_idx)
  candidates <- select_anchors(fd$mzmed, fd$rtmed, lengths(detected_files), n_qc)
  hits <- match_anchor_peaks(fd$mzmed[candidates], fd$rtmed[candidates], qc_peaks, n_qc)
  clear <- ambiguous_share(hits) <= ANCHOR_MAX_AMBIGUOUS
  hits <- hits[clear, , drop = FALSE]
  found <- which(!is.na(hits))
  raw <- matrix(NA_real_, nrow(hits), ncol(hits))
  raw[found] <- unadjust_rt(qc_peaks$rt[hits[found]], qc_idx[qc_peaks$file[hits[found]]], rt_adjusted, rt_raw)
  list(
    anchors = candidates[clear], n_ambiguous = sum(!clear), hits = hits,
    rt_aligned = matrix(qc_peaks$rt[hits], nrow(hits)), rt_raw = raw
  )
}

#' Per anchor, the width of the central 90% of its retention times over the
#' QC files, raw and aligned.
#'
#' @param rt_raw,rt_aligned Matrices, anchors x QC files (NA = not found).
anchor_rt_spread <- function(rt_raw, rt_aligned) {
  width <- function(m) {
    apply(m, 1, function(x) diff(stats::quantile(x, c(0.05, 0.95), na.rm = TRUE, names = FALSE)))
  }
  data.frame(raw_s = width(rt_raw), aligned_s = width(rt_aligned))
}

#' Per QC file, how far its anchors sit from each anchor's median retention
#' time over the QC files: offset (median signed) and distance (median
#' absolute), raw and aligned.
#'
#' @param rt_raw,rt_aligned Matrices, anchors x QC files (NA = not found).
file_rt_deviation <- function(rt_raw, rt_aligned) {
  deviation <- function(m) m - apply(m, 1, stats::median, na.rm = TRUE)
  per_file <- function(m) apply(m, 2, function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE))
  raw <- deviation(rt_raw)
  aligned <- deviation(rt_aligned)
  data.frame(
    anchors_found = colSums(!is.na(rt_aligned)),
    raw_offset_s = per_file(raw),
    aligned_offset_s = per_file(aligned),
    raw_dev_s = per_file(abs(raw)),
    aligned_dev_s = per_file(abs(aligned))
  )
}

#' Per batch, in injection order: the QC files' typical offsets and
#' distances, and how many files alignment made worse (`files$worse`).
#'
#' @param files `file_rt_deviation()` with batch, injection_order and worse.
#' @param n_anchors Number of anchors.
#' @param tol Tolerated offset (s).
summarise_alignment_by_batch <- function(files, n_anchors, tol) {
  med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  rows <- lapply(split(files, files$batch), function(b) {
    data.frame(
      batch = b$batch[1],
      first_injection = min(b$injection_order),
      qc_files = nrow(b),
      anchors_found_pct = round(100 * med(b$anchors_found) / n_anchors),
      raw_offset_s = med(b$raw_offset_s),
      aligned_offset_s = med(b$aligned_offset_s),
      aligned_dev_s = med(b$aligned_dev_s),
      files_worse = sum(b$worse, na.rm = TRUE),
      anchors_found_wide_pct = if (is.null(b$anchors_found_wide)) NA_real_ else round(100 * med(b$anchors_found_wide) / n_anchors),
      mz_offset_ppm = if (is.null(b$mz_offset_ppm)) NA_real_ else med(b$mz_offset_ppm),
      wide_aligned_offset_s = if (is.null(b$wide_aligned_offset_s)) NA_real_ else med(b$wide_aligned_offset_s),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$first_injection), , drop = FALSE]
  out$first_injection <- NULL
  if (all(is.na(out$anchors_found_wide_pct))) {
    out[c("anchors_found_wide_pct", "mz_offset_ppm", "wide_aligned_offset_s")] <- NULL
  }
  few <- out$anchors_found_pct < 50
  # A few-anchor batch's offset rests on a handful of compounds: noted as
  # few anchors, not as still offset.
  notes <- cbind(
    ifelse(!few & !is.na(out$aligned_offset_s) & abs(out$aligned_offset_s) > tol, "still offset", ""),
    ifelse(few, "few anchors found", ""),
    if (is.null(out$mz_offset_ppm)) "" else ifelse(!is.na(out$mz_offset_ppm) & abs(out$mz_offset_ppm) > MZ_OFF_PPM, "m/z off", "")
  )
  out$note <- apply(notes, 1, function(x) paste(x[x != ""], collapse = "; "))
  rownames(out) <- NULL
  out
}

#' The alignment verdict: does the alignment bring compounds within `tol`
#' of each other across the QC files?
#'
#' @param spread `anchor_rt_spread()`.
#' @param files `file_rt_deviation()` with `worse`.
#' @param batches `summarise_alignment_by_batch()`.
#' @param peak_width Median peak width (s); `tol` is half of it by default.
#' @param max_worse_anchor_share Share of anchors whose spread alignment may
#'   grow by more than `tol` (local over-warping: a problem in one RT region
#'   that the per-batch and per-file medians hide).
#' @param method The alignment method, for the verdict's wording.
#' @return Report lines; the last starts with "VERDICT:".
alignment_verdict <- function(spread, files, batches, peak_width,
                              tol = ALIGN_TOL_PEAK_WIDTHS * peak_width,
                              max_worse_share = ALIGN_MAX_WORSE_SHARE,
                              max_worse_anchor_share = ALIGN_MAX_WORSE_ANCHOR_SHARE,
                              method = "obiwarp") {
  raw <- stats::median(spread$raw_s, na.rm = TRUE)
  aligned <- stats::median(spread$aligned_s, na.rm = TRUE)
  offset <- batches$batch[grepl("still offset", batches$note)]
  few <- batches$batch[grepl("few anchors", batches$note)]
  n_worse <- sum(files$worse, na.rm = TRUE)
  worse_share <- n_worse / nrow(files)

  lines <- character(0)
  if (raw <= peak_width) {
    lines <- c(lines, "- Drift before alignment was already within a peak width: obiwarp had little to correct.")
  }
  if (length(few) > 0) {
    lines <- c(lines, sprintf(
      "- %d batch(es) can't be judged: fewer than half the anchors found (%s). mz_offset_ppm and wide_aligned_offset_s show whether they're off in m/z (mass calibration) or RT.",
      length(few), paste(few, collapse = ", ")
    ))
  }
  problems <- character(0)
  if (aligned > peak_width) {
    problems <- c(problems, sprintf(
      "a compound's RT still spreads over %.1f s across the QC files, more than a peak width (%.1f s)",
      aligned, peak_width
    ))
  }
  if (aligned > raw) {
    problems <- c(problems, sprintf("alignment increased the typical spread (%.1f s -> %.1f s)", raw, aligned))
  }
  if (length(offset) > 0) {
    problems <- c(problems, sprintf(
      "%d batch(es) still offset by more than %.1f s (under-correction): %s",
      length(offset), tol, paste(offset, collapse = ", ")
    ))
  }
  worse_anchors <- mean(spread$aligned_s > spread$raw_s + tol, na.rm = TRUE)
  if (!is.na(worse_anchors) && worse_anchors > max_worse_anchor_share) {
    problems <- c(problems, sprintf(
      "alignment spread %.0f%% of compounds more than %.1f s further than before (over-warping in places; see the RT regions)",
      100 * worse_anchors, tol
    ))
  }
  if (worse_share > max_worse_share) {
    problems <- c(problems, sprintf(
      "alignment moved %d of %d QC files (%.0f%%) more than %.1f s further from the rest (over-warping)",
      n_worse, nrow(files), 100 * worse_share, tol
    ))
  }
  verdict <- if (length(problems) == 0) {
    sprintf("VERDICT: the %s alignment is good enough; no tuning needed.", method)
  } else {
    paste0("VERDICT: the ", method, " alignment needs attention -- ", paste(problems, collapse = "; "), ".")
  }
  c(lines, verdict)
}

#' Features where a file has two or more detected peaks, and what separates
#' the two largest: retention time (more than a peak width apart: two
#' compounds, `bw` too wide), m/z (more than `ppm`: two ions, `binSize` too
#' wide), or neither (one peak picked twice: peak picking, not grouping).
#'
#' @param feature,file,mz,rt,into Per detected peak assigned to a feature.
#' @param n_features Number of features.
#' @param peak_width Median peak width (s).
#' @return One-row data.frame of percentages and median gaps.
merged_peak_summary <- function(feature, file, mz, rt, into, n_features, peak_width, ppm = ANCHOR_PPM) {
  o <- order(feature, file, -into)
  feature <- feature[o]
  file <- file[o]
  new_cell <- c(TRUE, feature[-1] != feature[-length(feature)] | file[-1] != file[-length(file)])
  cell <- cumsum(new_cell)
  rank <- sequence(tabulate(cell))
  second <- which(rank == 2)
  first <- second - 1L
  rt_gap <- abs(rt[o][second] - rt[o][first])
  mz_gap <- 1e6 * abs(mz[o][second] - mz[o][first]) / mz[o][first]
  rt_apart <- rt_gap > peak_width
  mz_apart <- !rt_apart & mz_gap > ppm
  pct <- function(x) if (length(x) == 0) 0 else round(100 * mean(x), 1)
  data.frame(
    features_pct = round(100 * length(unique(feature[second])) / n_features, 1),
    cells_pct = round(100 * length(second) / max(cell, 1), 2),
    rt_apart_pct = pct(rt_apart),
    mz_apart_pct = pct(mz_apart),
    picked_twice_pct = pct(!rt_apart & !mz_apart),
    median_rt_gap_s = if (length(second)) round(stats::median(rt_gap), 1) else NA_real_,
    median_mz_gap_ppm = if (length(second)) round(stats::median(mz_gap), 1) else NA_real_
  )
}

#' Likely split compounds: feature pairs with the same m/z (within `ppm`)
#' and close retention times, each detected in at least `min_each` of the
#' QC files and together in at least `min_union`, but rarely in the same
#' file (at most `max_overlap` of the smaller one's files). One compound
#' whose files were divided between two features, typically by batch.
#'
#' @param mz,rt Per feature.
#' @param detected_files Per feature, the QC files (1..n_qc) it was
#'   detected in.
#' @param n_qc Number of QC files.
#' @return data.frame(feature_a, feature_b, mz, rt_a, rt_b, qc_files_a,
#'   qc_files_b, shared), largest combined coverage first.
find_split_pairs <- function(mz, rt, detected_files, n_qc, ppm = ANCHOR_PPM, rt_window = ANCHOR_RT_WINDOW_S,
                             min_each = 0.05, min_union = 0.5, max_overlap = 0.1) {
  n_detected <- lengths(detected_files)
  eligible <- which(n_detected >= min_each * n_qc)
  pairs <- close_feature_pairs(mz[eligible], rt[eligible], ppm, rt_window)
  a <- eligible[pairs$a]
  b <- eligible[pairs$b]
  shared <- vapply(seq_along(a), function(k) length(intersect(detected_files[[a[k]]], detected_files[[b[k]]])), integer(1))
  union <- n_detected[a] + n_detected[b] - shared
  keep <- union >= min_union * n_qc & shared <= max_overlap * pmin(n_detected[a], n_detected[b])
  out <- data.frame(
    feature_a = a[keep], feature_b = b[keep],
    mz = round(mz[a[keep]], 4), rt_a = round(rt[a[keep]], 1), rt_b = round(rt[b[keep]], 1),
    qc_files_a = n_detected[a[keep]], qc_files_b = n_detected[b[keep]], shared = shared[keep]
  )
  out[order(-(out$qc_files_a + out$qc_files_b)), , drop = FALSE]
}

#' The batches where a feature was detected in at least half of the batch's
#' QC files, as "first..last (n)".
#'
#' @param detected QC file indices the feature was detected in.
#' @param qc_batch Batch per QC file.
#' @param batch_levels Batches in injection order.
describe_batches <- function(detected, qc_batch, batch_levels) {
  share <- tabulate(match(qc_batch[detected], batch_levels), length(batch_levels)) /
    tabulate(match(qc_batch, batch_levels), length(batch_levels))
  b <- batch_levels[!is.na(share) & share >= 0.5]
  if (length(b) == 0) {
    return("none")
  }
  if (length(b) == 1) b else sprintf("%s..%s (%d)", b[1], b[length(b)], length(b))
}

#' m/z width (ppm) of a peak-density bin at `mz`. xcms 4 bins are `binSize`
#' wide plus `ppm` of the m/z.
bin_width_ppm <- function(bin_size, ppm, mz) {
  round(1e6 * bin_size / mz + ppm)
}

#' Where in the run alignment helps or hurts: anchors binned by their median
#' RT, with the median spread before and after alignment, and the share whose
#' spread alignment grew by more than `tol`.
#'
#' @param anchor_rt Per anchor, its median aligned RT.
#' @param spread `anchor_rt_spread()`.
#' @param tol Tolerated growth (s).
spread_by_rt_region <- function(anchor_rt, spread, tol, width = RT_REGION_S) {
  bin <- floor(anchor_rt / width)
  rows <- lapply(split(seq_along(anchor_rt), bin), function(i) {
    data.frame(
      rt_from = bin[i[1]] * width, rt_to = (bin[i[1]] + 1) * width, anchors = length(i),
      raw_spread_s = round(stats::median(spread$raw_s[i], na.rm = TRUE), 2),
      aligned_spread_s = round(stats::median(spread$aligned_s[i], na.rm = TRUE), 2),
      worse_pct = round(100 * mean(spread$aligned_s[i] > spread$raw_s[i] + tol, na.rm = TRUE))
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$rt_from), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Per split pair, the gap between its two features' median RTs before
#' (raw) and after alignment. Halves that sat together before alignment (raw
#' gap under half the aligned gap) were split by alignment; otherwise they
#' were apart already and alignment didn't bring them together.
#'
#' @param feature_a,feature_b Feature indices per pair.
#' @param peak_feature,rt_aligned,rt_raw Per QC peak of those features.
split_pair_rt_gaps <- function(feature_a, feature_b, peak_feature, rt_aligned, rt_raw) {
  aligned <- tapply(rt_aligned, peak_feature, stats::median)
  raw <- tapply(rt_raw, peak_feature, stats::median)
  a <- as.character(feature_a)
  b <- as.character(feature_b)
  aligned_gap <- unname(abs(aligned[a] - aligned[b]))
  raw_gap <- unname(abs(raw[a] - raw[b]))
  data.frame(
    rt_gap_raw_s = round(raw_gap, 1),
    rt_gap_aligned_s = round(aligned_gap, 1),
    cause = ifelse(raw_gap < aligned_gap / 2, "alignment", "before alignment"),
    stringsAsFactors = FALSE
  )
}

#' Regroup the QC peaks at other bw values, keeping the m/z bin in use, and
#' count for each: compounds split between features (find_split_pairs())
#' and feature x file cells with two peaks more than a peak width apart
#' (two compounds merged). The trade-off behind the bw in use.
#'
#' @param peaks Matrix with mz, rt, sample (1..n_qc), into: detected QC peaks.
#' @param n_qc Number of QC files.
#' @param bws bw values to try.
#' @param bin_size,bin_ppm The m/z bin in use.
#' @param peak_width Median peak width (s).
#' @param min_fraction Features need peaks in this share of the QC files
#'   (the pipeline's correspondence value).
bw_trials <- function(peaks, n_qc, bws, bin_size, bin_ppm, peak_width, min_fraction = 0.2) {
  rows <- lapply(bws, function(bw) {
    features <- xcms::do_groupChromPeaks_density(
      peaks[, c("mz", "rt", "sample"), drop = FALSE], sampleGroups = rep("QC", n_qc), bw = bw,
      minFraction = min_fraction, binSize = bin_size, ppm = bin_ppm
    )
    idx <- if (nrow(features) == 0) list() else features$peakidx
    detected <- lapply(idx, function(i) unique(peaks[i, "sample"]))
    splits <- find_split_pairs(features$mzmed, features$rtmed, detected, n_qc)
    pk <- unlist(idx)
    merged <- merged_peak_summary(
      rep(seq_along(idx), lengths(idx)), peaks[pk, "sample"], peaks[pk, "mz"], peaks[pk, "rt"], peaks[pk, "into"],
      max(length(idx), 1), peak_width
    )
    data.frame(
      bw = bw,
      features = length(idx),
      common_features = sum(lengths(detected) >= 0.5 * n_qc),
      split_pairs = nrow(splits),
      merged_rt_apart_cells_pct = round(merged$cells_pct * merged$rt_apart_pct / 100, 3),
      double_cells_pct = merged$cells_pct
    )
  })
  do.call(rbind, rows)
}
