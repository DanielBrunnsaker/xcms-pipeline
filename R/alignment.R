# Retention-time alignment: peakGroups (default) or obiwarp, with fixed
# settings (DEVELOPMENT.md). Both write alignment_log.csv.

ALIGNMENT_SHIFT_FACTOR <- 4 # flag max RT shift above this multiple of the batch's 75th percentile
ALIGNMENT_MAX_FAILED_FRACTION <- 0.05 # stop if obiwarp fails for more files: a systematic problem
OBIWARP_GAP_THRESHOLD <- 1e6 # never cut files at scan-time gaps (robust_adjust_rtime()); xcms default 5

PEAKGROUPS_SETTINGS <- list(
  span = 0.3, # loess span (IPO's range 0.1-0.3, xcms default 0.2)
  min_fraction = 0.9, # a peak group needs peaks in this share of the fitted files...
  extra_peaks_share = 0.1, # ...and extra peaks in at most this share (xcms's extraPeaks is a count)
  first_bw_factor = 2, # first grouping bw, in median peak widths: bridges drift before alignment
  first_bin_size = 0.015, # first grouping m/z bin (Da)
  min_file_group_share = 0.5, # a file is fitted only with peaks in this share of the groups
  min_groups = 50 # stop below this many peak groups
)

#' Align a group, flag large shifts and write alignment_log.csv.
#'
#' peakgroups keeps every file; obiwarp drops files it can't align and uses
#' at most 4 workers (each holds a copy of the group).
#'
#' @param xdata XCMSnExp with peaks picked, not aligned.
#' @param sheet Sample sheet rows in xdata's file order.
#' @param method "peakgroups" or "obiwarp".
#' @param out_dir Where to write alignment_log.csv (NULL = don't).
#' @return list(xdata, kept_idx, log). Filter other per-file vectors by
#'   `kept_idx`.
align_group <- function(xdata, sheet, method = "peakgroups", out_dir = NULL) {
  result <- if (method == "obiwarp") {
    center <- center_sample_index(sheet$sample_type, sheet$injection_order, sheet$qc_flagged)
    robust_adjust_rtime(xdata, xcms::ObiwarpParam(centerSample = center), n_workers = 4)
  } else {
    align_peakgroups(xdata, sheet$sample_type, sheet$injection_order, qc_flags(sheet[["failed_injection"]], nrow(sheet)))
  }
  result$log <- report_alignment(result$log, out_dir, sheet$batch)
  result
}

#' obiwarp reference: the non-flagged sQC (else ltQC) closest to the median
#' injection order.
#'
#' @param qc_flagged Logical per file (NULL/NA = not flagged).
#' @return list(idx, type), or NULL if there is no usable QC.
select_center_sample <- function(sample_types, injection_order, qc_flagged = NULL) {
  qc_flagged <- qc_flags(qc_flagged, length(sample_types))

  median_order <- stats::median(injection_order)
  closest_to_median <- function(idx) idx[which.min(abs(injection_order[idx] - median_order))]

  sqc_idx <- which(sample_types == "sQC" & !qc_flagged)
  if (length(sqc_idx) > 0) {
    return(list(idx = closest_to_median(sqc_idx), type = "sQC"))
  }

  ltqc_idx <- which(sample_types == "ltQC" & !qc_flagged)
  if (length(ltqc_idx) > 0) {
    return(list(idx = closest_to_median(ltqc_idx), type = "ltQC"))
  }

  NULL
}

#' Index of the obiwarp reference (select_center_sample()), else the
#' positional middle file. Logged.
#'
#' @return Integer (ObiwarpParam's centerSample needs one).
center_sample_index <- function(sample_types, injection_order, qc_flagged = NULL) {
  middle <- as.integer(floor(stats::median(seq_along(sample_types))))
  center <- select_center_sample(sample_types, injection_order, qc_flagged)
  if (is.null(center)) {
    message(sprintf("Obiwarp reference: no non-flagged sQC/ltQC available, using the positional middle file (%d).", middle))
    return(middle)
  }
  message(sprintf(
    "Obiwarp reference: file %d (%s, injection order %s), the non-flagged %s closest to the median injection order.",
    center$idx, sample_types[center$idx], injection_order[center$idx], center$type
  ))
  center$idx
}

#' Stop if obiwarp failed for more than `max_fraction` of the files (and more
#' than one): that points to a systematic problem, not bad files.
#'
#' @param failed Logical per aligned (non-reference) file.
#' @param reasons,files Failure reason and file name per file.
check_alignment_failures <- function(failed, reasons, files, max_fraction = ALIGNMENT_MAX_FAILED_FRACTION) {
  n_failed <- sum(failed)
  if (n_failed > 1 && n_failed > max_fraction * length(failed)) {
    stop(sprintf(
      paste0(
        "obiwarp failed for %d of %d files (more than %g%%) -- too many to be bad files, so ",
        "probably a systematic problem. Not excluding them. First failures:\n  %s"
      ),
      n_failed, length(failed), 100 * max_fraction,
      paste(utils::head(sprintf("%s: %s", files[failed], reasons[failed]), 5), collapse = "\n  ")
    ), call. = FALSE)
  }
  invisible(n_failed)
}

#' obiwarp, each file against the reference separately; a file that fails is
#' dropped instead of failing the group.
#'
#' xcms's obiwarp has open bugs (github.com/sneumann/xcms/issues/366, #242)
#' that a few files trigger, and a bulk adjustRtime() stops at the first.
#' Results equal the bulk call: each file is aligned only against the
#' reference. Scan-time gaps are never cut (OBIWARP_GAP_THRESHOLD): Waters
#' MRT files have a lockmass gap after scan 1 (DEVELOPMENT.md).
#'
#' @param xdata XCMSnExp with peaks picked, not aligned.
#' @param obiwarp_param xcms::ObiwarpParam with `centerSample` set.
#' @param n_workers Parallel workers (each holds a copy of `xdata`).
#' @return list(xdata = kept files, in input order; kept_idx; log = one row
#'   per input file: status reference/aligned/excluded, reason, shifts).
robust_adjust_rtime <- function(xdata, obiwarp_param, n_workers = default_worker_count()) {
  filepaths <- xcms::fileNames(xdata)
  n_files <- length(filepaths)
  # Slot access: xcms doesn't export centerSample().
  center_idx <- obiwarp_param@centerSample
  obiwarp_param@rtimeDifferenceThreshold <- OBIWARP_GAP_THRESHOLD
  candidate_idx <- setdiff(seq_len(n_files), center_idx)
  spectra_per_file <- tabulate(xcms::fromFile(xdata), nbins = n_files)

  align_one <- function(i) {
    pair_idx <- sort(c(center_idx, i))
    pair_xdata <- xcms::filterFile(xdata, file = pair_idx)
    pair_param <- obiwarp_param
    pair_param@centerSample <- match(center_idx, pair_idx)

    result <- tryCatch(xcms::adjustRtime(pair_xdata, param = pair_param), error = function(e) e)
    if (inherits(result, "error")) {
      return(list(ok = FALSE, reason = conditionMessage(result)))
    }
    adjusted <- xcms::adjustedRtime(result, bySample = TRUE)
    candidate_rt <- adjusted[[match(i, pair_idx)]]
    reference_rt <- adjusted[[match(center_idx, pair_idx)]]

    # obiwarp can "succeed" with a wrong-length result, which would later fail
    # without naming the file.
    if (length(candidate_rt) != spectra_per_file[i]) {
      return(list(ok = FALSE, reason = sprintf(
        "adjusted rtime length mismatch (got %d values, expected %d spectra)",
        length(candidate_rt), spectra_per_file[i]
      )))
    }
    if (length(reference_rt) != spectra_per_file[center_idx]) {
      return(list(ok = FALSE, reason = sprintf(
        "reference's adjusted rtime length mismatch in this pairing (got %d values, expected %d spectra)",
        length(reference_rt), spectra_per_file[center_idx]
      )))
    }

    list(ok = TRUE, candidate_rt = candidate_rt, reference_rt = reference_rt)
  }

  message(sprintf(
    "Aligning %d file(s) individually against the reference (%d worker(s)) -- isolates any single-file obiwarp failure instead of crashing the whole group...",
    length(candidate_idx), n_workers
  ))
  results <- BiocParallel::bplapply(candidate_idx, align_one, BPPARAM = bp_workers(workers = n_workers))

  reference_rt <- NULL
  adjusted_rt <- vector("list", n_files)
  status <- rep("reference", n_files)
  reason <- rep(NA_character_, n_files)

  for (k in seq_along(candidate_idx)) {
    i <- candidate_idx[k]
    res <- results[[k]]
    if (res$ok) {
      adjusted_rt[[i]] <- res$candidate_rt
      if (is.null(reference_rt)) reference_rt <- res$reference_rt
      status[i] <- "aligned"
    } else {
      message(sprintf("Excluding %s from alignment: %s", basename(filepaths[i]), res$reason))
      status[i] <- "excluded"
      reason[i] <- res$reason
    }
  }

  check_alignment_failures(status[candidate_idx] == "excluded", reason[candidate_idx], basename(filepaths[candidate_idx]))
  if (is.null(reference_rt)) {
    stop("Every file failed to align against the reference -- nothing usable survived.", call. = FALSE)
  }
  adjusted_rt[[center_idx]] <- reference_rt
  kept_idx <- which(status != "excluded")

  final_xdata <- xcms::filterFile(xdata, file = kept_idx)
  xcms::adjustedRtime(final_xdata) <- adjusted_rt[kept_idx]

  raw_rt <- xcms::rtime(xdata, bySample = TRUE, adjusted = FALSE)
  shift <- lapply(seq_len(n_files), function(i) {
    if (i %in% kept_idx) abs(adjusted_rt[[i]] - raw_rt[[i]]) else NA_real_
  })
  log <- data.frame(
    file = basename(filepaths),
    filepath = filepaths,
    status = status,
    reason = reason,
    method = "obiwarp",
    median_shift_s = vapply(shift, stats::median, numeric(1)),
    max_shift_s = vapply(shift, max, numeric(1)),
    stringsAsFactors = FALSE
  )

  list(xdata = final_xdata, kept_idx = kept_idx, log = log)
}

#' Flag files whose maximum RT shift exceeds `factor` times the 75th
#' percentile of the other aligned files in their batch. Diagnostic only: a
#' large shift can be genuine.
#'
#' @param batches Batch per log row; NULL = one batch.
#' @param min_files Aligned files a batch needs for a reference.
#' @return `log` with `shift_reference_s` and `shift_flagged`.
flag_alignment_shifts <- function(log, batches = NULL, factor = ALIGNMENT_SHIFT_FACTOR, min_files = 3) {
  if (is.null(batches)) batches <- rep("__all__", nrow(log))
  log$shift_reference_s <- NA_real_
  aligned <- log$status == "aligned" & !is.na(log$max_shift_s)
  for (b in unique(batches)) {
    idx <- which(batches %in% b & aligned)
    if (length(idx) >= min_files) {
      log$shift_reference_s[batches %in% b] <- stats::quantile(log$max_shift_s[idx], 0.75, names = FALSE)
    }
  }
  log$shift_flagged <- aligned & !is.na(log$shift_reference_s) & log$shift_reference_s > 0 &
    log$max_shift_s > factor * log$shift_reference_s
  log
}

#' Flag large shifts, warn about flagged and excluded files, and write
#' alignment_log.csv.
#'
#' @param log From robust_adjust_rtime() or peakgroups_alignment_log().
#' @param out_dir Where to write alignment_log.csv (NULL = don't).
#' @param batches Batch per file.
#' @return `log` with the shift flags.
report_alignment <- function(log, out_dir = NULL, batches = NULL) {
  log <- flag_alignment_shifts(log, batches)
  shift_flagged <- which(log$shift_flagged)
  if (length(shift_flagged) > 0) {
    message(sprintf(
      "WARNING: %d file(s) needed a retention-time shift more than %gx their batch's typical maximum -- kept, but check them (alignment_log.csv, shift_flagged): %s",
      length(shift_flagged), ALIGNMENT_SHIFT_FACTOR,
      paste(sprintf(
        "%s (%.0f s vs batch %.0f s)", log$file[shift_flagged],
        log$max_shift_s[shift_flagged], log$shift_reference_s[shift_flagged]
      ), collapse = ", ")
    ))
  }

  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    log_path <- file.path(out_dir, "alignment_log.csv")
    write.csv(log, log_path, row.names = FALSE)
    message(sprintf("Saved per-file alignment outcome (aligned/excluded + reason) to: %s", log_path))
  }
  n_excluded <- sum(log$status == "excluded")
  if (n_excluded > 0) {
    message(sprintf(
      "WARNING: %d file(s) excluded from this group's alignment/feature table due to obiwarp failures -- see alignment_log.csv for which and why.",
      n_excluded
    ))
  }
  log
}

#' xcms's peakGroups `extraPeaks` (a count of files) from a share of the files.
peakgroups_extra_peaks <- function(n_files, share) {
  max(1L, as.integer(ceiling(share * n_files)))
}

#' Which files (columns of `pgm`, NA = no peak) have peaks in at least
#' `min_share` of the peak groups.
files_with_enough_groups <- function(pgm, min_share) {
  colMeans(!is.na(pgm)) >= min_share
}

#' Peak groups for peakGroups alignment: a wide first grouping on the raw RTs
#' over `candidates`, then xcms's adjustRtimePeakGroups().
#'
#' @param candidates Indices of the files the groups are defined on.
#' @param peak_width Median peak width (s).
#' @return Groups x `candidates` matrix of raw RTs (NA = no peak).
peakgroups_matrix <- function(xdata, candidates, settings, peak_width) {
  groups <- rep(NA_character_, length(xcms::fileNames(xdata)))
  groups[candidates] <- "fit"
  first <- xcms::groupChromPeaks(xdata, xcms::PeakDensityParam(
    sampleGroups = groups, bw = settings$first_bw_factor * peak_width,
    binSize = settings$first_bin_size, minFraction = settings$min_fraction
  ))
  pgm <- xcms::adjustRtimePeakGroups(first, xcms::PeakGroupsParam(
    minFraction = settings$min_fraction,
    extraPeaks = peakgroups_extra_peaks(length(candidates), settings$extra_peaks_share),
    subset = candidates
  ))
  if (is.null(pgm)) matrix(numeric(0), 0, length(candidates)) else pgm
}

#' Adjusted scan times: xcms's loess fit per fitted file; other files are
#' adjusted from the fitted files around them (subsetAdjust "average"). xcms
#' takes neighbours by file position, so files are passed in injection order.
#'
#' @param raw Scan times per file before alignment, in data order.
#' @param pgm Peak groups x fitted files, columns in `fitted` order.
#' @param fitted Indices of the fitted files.
#' @return Adjusted scan times per file, in data order.
peakgroups_adjusted_rtime <- function(raw, pgm, fitted, injection_order, span) {
  ord <- order(injection_order)
  pos <- match(fitted, ord)
  o <- order(pos)
  adjusted <- xcms::do_adjustRtime_peakGroups(
    rtime = unname(raw[ord]), peakGroupsMatrix = pgm[, o, drop = FALSE], subset = pos[o], span = span
  )
  out <- vector("list", length(raw))
  out[ord] <- adjusted
  out
}

#' peakGroups alignment log: status "aligned" (fitted) or "adjusted" (from
#' the fitted files around it, with the reason), and the shift per file.
#'
#' @param raw,adjusted Scan times per file before and after alignment.
#' @param group_share Per file, share of peak groups with a peak (NA if not
#'   a candidate).
#' @param failed Logical per file: failed injection.
peakgroups_alignment_log <- function(filepaths, raw, adjusted, fitted, sample_types, group_share, min_share,
                                     failed = rep(FALSE, length(filepaths))) {
  is_fitted <- seq_along(filepaths) %in% fitted
  around <- "adjusted from the fitted files around it"
  reason <- ifelse(
    is_fitted, NA_character_,
    ifelse(
      sample_types == "Blank", paste("blank:", around),
      ifelse(
        failed, paste("failed injection:", around),
        sprintf("peaks in %.0f%% of the peak groups (< %.0f%%): %s", 100 * group_share, 100 * min_share, around)
      )
    )
  )
  shift <- Map(function(a, r) abs(a - r), adjusted, raw)
  data.frame(
    file = basename(filepaths),
    filepath = filepaths,
    status = ifelse(is_fitted, "aligned", "adjusted"),
    reason = reason,
    method = "peakGroups",
    group_share = round(group_share, 3),
    median_shift_s = vapply(shift, stats::median, numeric(1)),
    max_shift_s = vapply(shift, max, numeric(1)),
    stringsAsFactors = FALSE
  )
}

#' Align with peakGroups, one loess fit per file (DEVELOPMENT.md).
#'
#' Blanks and failed injections don't define the peak groups. They, and files
#' with peaks in too few groups (one such file would change every file's fit
#' in xcms), are adjusted from the fitted files around them.
#'
#' @param xdata XCMSnExp with peaks picked, not aligned.
#' @param failed Logical per file: failed injection.
#' @return list(xdata, kept_idx = every file, log).
align_peakgroups <- function(xdata, sample_types, injection_order, failed = rep(FALSE, length(sample_types)),
                             settings = PEAKGROUPS_SETTINGS) {
  filepaths <- xcms::fileNames(xdata)
  candidates <- which(sample_types != "Blank" & !failed)
  cp <- xcms::chromPeaks(xdata)
  peak_width <- stats::median(cp[, "rtmax"] - cp[, "rtmin"])
  rm(cp)
  message(sprintf(
    "peakGroups: first grouping of %d files, blanks and failed injections left out (bw %.1f s = %g x median peak width; binSize %g Da)...",
    length(candidates), settings$first_bw_factor * peak_width, settings$first_bw_factor, settings$first_bin_size
  ))
  pgm <- peakgroups_matrix(xdata, candidates, settings, peak_width)
  if (nrow(pgm) < settings$min_groups) {
    stop(sprintf(
      paste0(
        "peakGroups found %d peak group(s) (compounds with peaks in %.0f%% of the files, blanks and failed injections left out), fewer than %d: ",
        "too few to align on. Check the data, or run step 3 with alignment=obiwarp."
      ),
      nrow(pgm), 100 * settings$min_fraction, settings$min_groups
    ), call. = FALSE)
  }
  enough <- files_with_enough_groups(pgm, settings$min_file_group_share)
  fitted <- candidates[enough]
  message(sprintf(
    "peakGroups: %d peak groups. Fitting %d files (span %g); adjusting %d from the fitted files around them (%d blank(s), %d failed injection(s), %d with peaks in fewer than %.0f%% of the groups).",
    nrow(pgm), length(fitted), settings$span, length(filepaths) - length(fitted),
    sum(sample_types == "Blank"), sum(failed & sample_types != "Blank"), sum(!enough), 100 * settings$min_file_group_share
  ))

  raw <- xcms::rtime(xdata, adjusted = FALSE, bySample = TRUE)
  adjusted <- peakgroups_adjusted_rtime(raw, pgm[, enough, drop = FALSE], fitted, injection_order, settings$span)
  xcms::adjustedRtime(xdata) <- adjusted

  group_share <- rep(NA_real_, length(filepaths))
  group_share[candidates] <- colMeans(!is.na(pgm))
  log <- peakgroups_alignment_log(
    filepaths, raw, adjusted, fitted, sample_types, group_share, settings$min_file_group_share, failed
  )
  list(xdata = xdata, kept_idx = seq_along(filepaths), log = log)
}
