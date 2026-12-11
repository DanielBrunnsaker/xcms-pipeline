# Retention-time alignment of a group: peakGroups (default) or obiwarp,
# chosen per run (scripts/run_peak_picking.R, `alignment`). Settings are
# fixed, not tuned. Both write alignment_log.csv and flag unusually large
# shifts. Why peakGroups by default: DEVELOPMENT.md, "RP is aligned with
# peakGroups".

ALIGNMENT_SHIFT_FACTOR <- 4 # flag max RT shift above this multiple of the batch's 75th percentile
# Stop if obiwarp fails for more than this share of a group's files (and more
# than one): that many points to a systematic problem, not bad files.
ALIGNMENT_MAX_FAILED_FRACTION <- 0.05
# obiwarp's rtimeDifferenceThreshold: scan-time gaps above this multiple of
# the median scan interval cut the file. Effectively never (see
# robust_adjust_rtime()); xcms's default is 5.
OBIWARP_GAP_THRESHOLD <- 1e6

# peakGroups settings (align_peakgroups()). Chosen on OPTIMA RP
# (2026-12-10).
PEAKGROUPS_SETTINGS <- list(
  # loess span: share of the peak groups each point of a file's curve uses.
  # IPO's range is 0.1-0.3 and xcms's default 0.2; 0.3 gave the tightest
  # tail on held-out compounds in RP NEG, 0.1 bent files.
  span = 0.3,
  # A peak group needs peaks in this share of the fitted files (xcms's
  # minFraction default).
  min_fraction = 0.9,
  # ...and at most this share of the fitted files as extra peaks (a second
  # peak in a file). xcms's extraPeaks is a count over all files, default 1,
  # which in thousands of files would exclude nearly every group.
  extra_peaks_share = 0.1,
  # First grouping, on the RTs before alignment, to find the peak groups:
  # bw in median peak widths, wide enough to bridge the drift (RP: a few
  # seconds, some files up to 6 s); m/z bin in Da.
  first_bw_factor = 2,
  first_bin_size = 0.015,
  # A file is fitted only if it has peaks in at least this share of the
  # peak groups; others (and blanks) are adjusted from the fitted files
  # before and after them in injection order. One file with very few groups
  # would otherwise make xcms change the fit for every file.
  min_file_group_share = 0.5,
  # Stop if fewer peak groups than this are found.
  min_groups = 50
)

#' Align a group, write alignment_log.csv and flag large shifts.
#'
#' - "peakgroups": align_peakgroups(); every file is kept. Blanks and failed
#'   injections (`sheet$failed_injection`) don't shape the fit; they're
#'   adjusted from the files around them.
#' - "obiwarp": each file against one reference QC (center_sample_index()),
#'   with xcms's default obiwarp settings; a file obiwarp can't align is
#'   dropped. At most 4 workers: each holds a copy of the whole group.
#'
#' @param xdata XCMSnExp with peaks picked, not aligned.
#' @param sheet Sample sheet rows in xdata's file order (sample_type,
#'   injection_order, qc_flagged, batch, failed_injection).
#' @param method "peakgroups" or "obiwarp".
#' @param out_dir If given, alignment_log.csv is written there.
#' @return list(xdata; kept_idx = input indices of the files kept; log).
#'   Callers must filter their other per-file vectors by `kept_idx`.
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

#' Choose the obiwarp reference file: the non-flagged sQC (else ltQC) whose
#' injection order is closest to the whole group's median, i.e. a vetted
#' file in the middle of the run.
#'
#' @param sample_types,injection_order One value per file, in xdata order.
#' @param qc_flagged Logical per file; NULL/NA = not flagged.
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

#' Index of the obiwarp reference file ("center sample"), logged: the QC
#' chosen by `select_center_sample()`, else xcms's positional middle file.
#'
#' @param sample_types,injection_order,qc_flagged One value per file.
#' @return Integer index (ObiwarpParam's centerSample slot only accepts integers).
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

#' Stop when obiwarp failed for more than `max_fraction` of the files (and
#' more than one). Excluding a few bad files is fine, but that many points
#' to a systematic problem: a scan-time gap setting once made 80 QCs fail,
#' and excluding them hid it.
#'
#' @param failed Logical per aligned (non-reference) file.
#' @param reasons,files Failure reason and file name per file.
#' @param max_fraction Allowed share of failed files.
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

#' Obiwarp-align each file against the reference separately, dropping
#' files that fail instead of failing the whole group.
#'
#' xcms's obiwarp has open bugs (github.com/sneumann/xcms/issues/366, #242)
#' that a few files can trigger, and a bulk adjustRtime() call stops on the
#' first failure. Results are the same as the bulk call: each file is only
#' ever aligned against the reference's profile. The cost is rebuilding the
#' reference profile once per file.
#'
#' obiwarp normally keeps only the part of a file before its first scan-time
#' gap (> 5x the median scan interval). Waters MRT files have a short gap
#' every 30 s, the first after scan 1 (lockmass), so every file was cut to
#' its first 0.1 s: files weren't aligned, and a file whose first scans were
#' timed differently from the reference's failed ("start_idx:end_idx:
#' argument of length 0"). Gaps are therefore never cut here; obiwarp's
#' alignment bridges them.
#'
#' @param xdata XCMSnExp with peaks picked, not yet adjusted.
#' @param obiwarp_param xcms::ObiwarpParam with `centerSample` set.
#' @param n_workers Parallel workers (each holds a copy of `xdata`).
#' @return list(xdata = reference + aligned files, in input order;
#'   kept_idx = their indices in the input, for filtering other per-file
#'   vectors; log = one row per input file: file, filepath, status
#'   (reference/aligned/excluded), reason, median_shift_s, max_shift_s).
robust_adjust_rtime <- function(xdata, obiwarp_param, n_workers = default_worker_count()) {
  filepaths <- xcms::fileNames(xdata)
  n_files <- length(filepaths)
  # Slot access: xcms doesn't export centerSample().
  center_idx <- obiwarp_param@centerSample
  obiwarp_param@rtimeDifferenceThreshold <- OBIWARP_GAP_THRESHOLD
  candidate_idx <- setdiff(seq_len(n_files), center_idx)
  # Used to catch results that don't error but have the wrong length.
  spectra_per_file <- tabulate(xcms::fromFile(xdata), nbins = n_files)

  align_one <- function(i) {
    pair_idx <- sort(c(center_idx, i))
    pair_xdata <- xcms::filterFile(xdata, file = pair_idx)
    pair_param <- obiwarp_param
    # The reference's position within the 2-file pair.
    pair_param@centerSample <- match(center_idx, pair_idx)

    result <- tryCatch(xcms::adjustRtime(pair_xdata, param = pair_param), error = function(e) e)
    if (inherits(result, "error")) {
      return(list(ok = FALSE, reason = conditionMessage(result)))
    }
    # bySample = TRUE gives one vector per file; the default is one flat vector.
    adjusted <- xcms::adjustedRtime(result, bySample = TRUE)
    candidate_rt <- adjusted[[match(i, pair_idx)]]
    reference_rt <- adjusted[[match(center_idx, pair_idx)]]

    # Obiwarp can also "succeed" with a wrong-length result. Caught here,
    # per file; later it would fail as an opaque "'y' must be one longer
    # than 'x'" that can't be traced to a file.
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

  # How far alignment moved each file (see flag_alignment_shifts()).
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

#' Flag files whose maximum retention-time shift is more than `factor` times
#' the 75th percentile of the other aligned files in their batch (the
#' reference, shifted 0, is left out). Diagnostic only: flagged files are
#' kept, since a large shift can be genuine.
#'
#' @param log `robust_adjust_rtime()`'s log.
#' @param batches Batch per log row; NULL = one batch.
#' @param factor Flag above this multiple of the batch reference.
#' @param min_files Minimum aligned files a batch needs for a reference.
#' @return `log` with `shift_reference_s` and `shift_flagged` added.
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

#' Flag unusual shifts in an alignment log (flag_alignment_shifts()), warn
#' about flagged and excluded files, and write alignment_log.csv.
#'
#' @param log robust_adjust_rtime()'s or peakgroups_alignment_log()'s log.
#' @param out_dir If given, alignment_log.csv is written there.
#' @param batches Batch per file, for flag_alignment_shifts().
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

#' xcms's peakGroups `extraPeaks` (a count over all fitted files) from a
#' share of the files.
peakgroups_extra_peaks <- function(n_files, share) {
  max(1L, as.integer(ceiling(share * n_files)))
}

#' Which files have peaks in at least `min_share` of the peak groups, so can
#' be fitted on their own.
#'
#' @param pgm Peak groups x files (NA = no peak).
#' @return Logical per column.
files_with_enough_groups <- function(pgm, min_share) {
  colMeans(!is.na(pgm)) >= min_share
}

#' Peak groups for peakGroups alignment: a first, wide peak-density grouping
#' on the RTs before alignment (blanks can't form a group), then xcms's
#' choice of groups with peaks in at least `min_fraction` of the candidate
#' files and few extra peaks (adjustRtimePeakGroups()).
#'
#' @param xdata XCMSnExp with peaks, not aligned.
#' @param candidates Indices of the files the groups are defined on.
#' @param settings PEAKGROUPS_SETTINGS.
#' @param peak_width Median peak width (s).
#' @return Matrix, groups x `candidates`: raw RTs, NA = no peak (0 rows if
#'   none).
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

#' peakGroups alignment's adjusted scan times: xcms's loess fit per fitted
#' file (do_adjustRtime_peakGroups()); every other file is adjusted from the
#' fitted files before and after it in injection order (xcms's subsetAdjust
#' "average"). xcms takes neighbours by file position, so files are handed
#' to it in injection order, whatever the data's file order.
#'
#' @param raw Scan times per file before alignment, in data order.
#' @param pgm Peak groups x fitted files (raw RTs), columns in `fitted` order.
#' @param fitted Indices of the fitted files.
#' @param injection_order Per file.
#' @param span loess span.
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

#' Alignment log for peakGroups, in align_group()'s format: status
#' "aligned" (fitted on its own) or "adjusted" (from the fitted files
#' around it, with the reason), and the shift per file.
#'
#' @param raw,adjusted Scan times per file before and after alignment.
#' @param fitted Indices of the fitted files.
#' @param group_share Per file, the share of peak groups it has peaks in
#'   (NA for blanks and failed injections).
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

#' Align a group with peakGroups (xcms's original method), fitting each
#' non-blank file on its own: compounds with peaks in nearly all files
#' (peakgroups_matrix()), and per file a smooth curve through their RT
#' deviations from the median (peakgroups_adjusted_rtime()). Blanks, failed
#' injections, and files with peaks in too few of the groups are adjusted
#' from the fitted files around them; the first two don't count towards the
#' peak groups either.
#'
#' @param xdata XCMSnExp with peaks picked, not aligned.
#' @param sample_types,injection_order Per file.
#' @param failed Logical per file: failed injection.
#' @param settings PEAKGROUPS_SETTINGS.
#' @return list(xdata, kept_idx = every file, log), as robust_adjust_rtime().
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
