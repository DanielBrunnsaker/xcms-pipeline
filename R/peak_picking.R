# Peak picking (IPO2-tuned centWave), alignment, correspondence and output,
# per column x polarity group.
#
# The Bioconductor setup (library(xcms), the IPO2 optimPP() patch) is at the
# bottom of this file, so the pure functions above it can be sourced and
# unit-tested without Bioconductor installed.

# Tunable settings, recorded in each run's run_info file.
CORRESPONDENCE_MIN_FRACTION <- 0.2 # a feature needs peaks in this share of some sample type
ALIGNMENT_SHIFT_FACTOR <- 4 # flag max RT shift above this multiple of the batch's 75th percentile
# Stop if obiwarp fails for more than this share of a group's files (and more
# than one): that many points to a systematic problem, not bad files.
ALIGNMENT_MAX_FAILED_FRACTION <- 0.05
# obiwarp's rtimeDifferenceThreshold: scan-time gaps above this multiple of
# the median scan interval cut the file. Effectively never (see
# robust_adjust_rtime()); xcms's default is 5.
OBIWARP_GAP_THRESHOLD <- 1e6

#' Read a cached result only if it was computed from the same inputs.
#'
#' The sidecar at `key_path` holds both key and value and is what gets read;
#' the plain value file (e.g. ipo_params.rds) is written too, for humans.
#' A value file with no sidecar (written before keys existed) is still
#' reused, with a message, rather than forcing hours of recomputation.
#'
#' @param value_path,key_path Plain cached value and its keyed sidecar.
#' @param key The current inputs, compared with `identical()`.
#' @param what Human-readable name for messages.
#' @return The cached value, or NULL if missing, unreadable, or stale.
read_keyed_cache <- function(value_path, key_path, key, what) {
  if (file.exists(key_path)) {
    stored <- tryCatch(readRDS(key_path), error = function(e) NULL)
    if (!is.null(stored) && identical(stored$key, key)) {
      message(sprintf("Using cached %s: %s", what, value_path))
      return(stored$value)
    }
    message(sprintf(
      "Cached %s at %s was computed from different inputs (files, QC flags, or params changed) -- recomputing.",
      what, value_path
    ))
    return(NULL)
  }

  if (!file.exists(value_path)) {
    return(NULL)
  }
  value <- tryCatch(readRDS(value_path), error = function(e) NULL)
  if (is.null(value)) {
    message(sprintf("Cached %s at %s failed to load -- recomputing.", what, value_path))
    return(NULL)
  }
  message(sprintf(
    "Using cached %s: %s (written before cache keys existed, so it can't be checked against the current sheet/flags -- pass fresh = true to rebuild it).",
    what, value_path
  ))
  value
}

#' Write a cached value for `read_keyed_cache()`. The sidecar is written
#' first and atomically, so an interrupted write never leaves an unkeyed
#' value that would be mistaken for a legacy cache.
write_keyed_cache <- function(value, value_path, key_path, key) {
  dir.create(dirname(value_path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- paste0(key_path, ".tmp")
  saveRDS(list(key = key, value = value), tmp_path)
  file.rename(tmp_path, key_path)
  saveRDS(value, value_path)
}

#' Pick a small, representative subset of QC files for IPO2 to tune on.
#'
#' - Non-flagged sQC if there are at least `min_qc`, else ltQC, else NULL
#'   (no tuning: study samples are too heterogeneous to tune on).
#' - More batches than `n`: one file from each of `n` batches spread over
#'   time. Otherwise `n` is spread across batches and across each batch's
#'   injection order.
#' - Sticks to one spectrum mode (centroid preferred) when that mode alone
#'   can fill the request, since IPO2 centroids all-or-nothing.
#'
#' @param group_sheet Sample sheet rows for one column x polarity group.
#' @param n Files to select (with many batches: batches to draw one file from).
#' @param min_qc Minimum non-flagged files for a QC type to be used.
#' @return File paths, or NULL if neither QC type qualifies.
select_ipo_subset <- function(group_sheet, n = 4, min_qc = 2) {
  prefer_uniform_mode <- function(rows, n) {
    is_profile <- get_spectrum_modes(rows) %in% "profile"
    if (sum(!is_profile) >= n) {
      rows[!is_profile, , drop = FALSE]
    } else if (sum(is_profile) >= n) {
      rows[is_profile, , drop = FALSE]
    } else {
      rows
    }
  }

  pick_spread <- function(rows, k) rows$filepath[spread_indices(nrow(rows), k)]

  pick_representative <- function(rows, n) {
    rows <- rows[order(rows$injection_order), ]
    batches <- unique(rows$batch)

    if (length(batches) <= 1) {
      return(pick_spread(rows, n))
    }

    if (length(batches) > n) {
      # More batches than files: n batches spread over time, middle file of each.
      batches <- batches[spread_indices(length(batches), n)]
      return(vapply(batches, function(b) {
        batch_rows <- rows[rows$batch == b, ]
        mid <- round((nrow(batch_rows) + 1) / 2)
        batch_rows$filepath[mid]
      }, character(1)))
    }

    # Otherwise share n out across batches as evenly as possible.
    per_batch_n <- rep(n %/% length(batches), length(batches))
    remainder <- n %% length(batches)
    if (remainder > 0) {
      per_batch_n[seq_len(remainder)] <- per_batch_n[seq_len(remainder)] + 1
    }
    names(per_batch_n) <- batches

    unlist(lapply(batches, function(b) {
      pick_spread(rows[rows$batch == b, ], per_batch_n[[b]])
    }), use.names = FALSE)
  }

  group_sheet <- group_sheet[!qc_flags(group_sheet[["qc_flagged"]], nrow(group_sheet)), , drop = FALSE]

  # Say so when a type is usable (>= min_qc) but has fewer than n files.
  return_subset <- function(rows, tier_label) {
    picked <- pick_representative(prefer_uniform_mode(rows, n), n)
    if (length(picked) < n) {
      message(sprintf(
        "Only %d %s file(s) available (of %d requested) for column: %s, polarity: %s%s -- optimizing against fewer files than ipo_subset_size.",
        length(picked), tier_label, n, group_sheet$column[1], group_sheet$polarity[1],
        if (length(unique(group_sheet$batch)) == 1) sprintf(", batch: %s", group_sheet$batch[1]) else ""
      ))
    }
    picked
  }

  for (qc_type in c("sQC", "ltQC")) {
    qc_rows <- group_sheet[group_sheet$sample_type == qc_type, , drop = FALSE]
    if (nrow(qc_rows) >= min_qc) {
      return(return_subset(qc_rows, qc_type))
    }
  }
  NULL
}

#' Tune centWave parameters with IPO2 for one group (or batch), cached.
#'
#' - Starts from the instrument's entry in R/instrument_params.R, or the
#'   generic default search space.
#' - Without enough non-flagged QCs, skips the search and uses the starting
#'   parameters as-is rather than tuning on heterogeneous study samples.
#' - The cache is keyed on the subset files, QC availability and search
#'   space, so re-flagging QCs or changing the subset re-runs the search.
#'
#' @param group_sheet Sample sheet rows for this group.
#' @param out_dir Group's output directory (e.g. output/RP_POS).
#' @param ipo_subset_size `n` for `select_ipo_subset()`.
#' @param fresh If TRUE, delete any cached result and checkpoint first.
#' @param min_qc Minimum non-flagged files for a QC type to count.
#' @return An xcms::CentWaveParam.
run_ipo_optimization <- function(group_sheet, out_dir, ipo_subset_size = 4, fresh = FALSE, min_qc = 2) {
  params_path <- file.path(out_dir, "ipo_params.rds")
  key_path <- file.path(out_dir, "ipo_params_key.rds")
  checkpoint_path <- file.path(out_dir, "ipo_checkpoint.rds")

  if (fresh) {
    if (file.exists(params_path) || file.exists(checkpoint_path)) {
      message("fresh = TRUE: ignoring any cached IPO2 result or checkpoint, re-optimizing from scratch.")
    }
    unlink(c(params_path, key_path, checkpoint_path))
  }

  instrument <- group_instrument(group_sheet)
  instrument_config <- get_instrument_params(
    instrument, group_sheet$column[1], group_sheet$polarity[1]
  )

  search_space <- if (!is.null(instrument_config)) {
    message(sprintf(
      "Using instrument-specific search space for %s / %s / %s",
      instrument, group_sheet$column[1], group_sheet$polarity[1]
    ))
    build_ipo2_search_space(instrument_config)
  } else {
    message("No instrument-specific config found; using generic default search space.")
    default_ipo2_search_space()
  }

  subset_files <- select_ipo_subset(group_sheet, n = ipo_subset_size, min_qc = min_qc)
  qc_available <- !is.null(subset_files)

  cache_key <- list(
    optimized = qc_available,
    subset_files = subset_files,
    search_space = search_space
  )
  cached <- read_keyed_cache(params_path, key_path, cache_key, "IPO2 params")
  if (!is.null(cached)) {
    return(cached)
  }
  unlink(c(params_path, key_path))

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (!qc_available) {
    batches <- unique(group_sheet$batch)
    batch_desc <- if (length(batches) == 1) sprintf("batch: %s, ", batches) else ""
    message(sprintf(
      "No usable QC (sQC or ltQC alone, non-flagged) for IPO optimization (%scolumn: %s, polarity: %s) -- skipping the IPO2 search (won't run it against regular study samples) and using the %s centWave starting point as-is.",
      batch_desc, group_sheet$column[1], group_sheet$polarity[1],
      if (!is.null(instrument_config)) "instrument-specific" else "generic default"
    ))
    centwave_param <- search_space$cwParam
    write_keyed_cache(centwave_param, params_path, key_path, cache_key)
    message(sprintf("Saved (un-optimized) params to: %s", params_path))
    return(centwave_param)
  }

  message(sprintf(
    "Running IPO2 optimization on %d file(s):\n  %s",
    length(subset_files), paste(subset_files, collapse = "\n  ")
  ))

  # Profile-mode subsets are centroided by patched_optimPP() (bottom of file).
  subset_modes <- get_spectrum_modes(group_sheet)[match(subset_files, group_sheet$filepath)]
  n_profile <- sum(subset_modes == "profile", na.rm = TRUE)
  needs_centroiding <- n_profile > 0
  if (needs_centroiding) {
    if (n_profile < length(subset_modes)) {
      warning(
        "IPO subset mixes profile- and centroid-mode files (neither mode ",
        "alone had enough candidates); centroiding the whole subset would ",
        "distort the already-centroid ones.",
        call. = FALSE
      )
    } else {
      message("IPO subset is profile-mode; centroiding it for the search (see patched_optimPP() at the bottom of this file).")
    }
  }
  old_opts <- options(
    xcms_pipeline.centroid_ipo_input = needs_centroiding,
    xcms_pipeline.ipo_checkpoint_path = checkpoint_path,
    xcms_pipeline.ipo_checkpoint_key = cache_key
  )
  on.exit(options(old_opts), add = TRUE)

  # A checkpoint from different inputs isn't comparable (its score came from
  # other files), so drop it. One with no key predates keys and is kept.
  checkpoint <- if (file.exists(checkpoint_path)) tryCatch(readRDS(checkpoint_path), error = function(e) NULL)
  if (file.exists(checkpoint_path)) {
    stale <- is.null(checkpoint) || ("key" %in% names(checkpoint) && !identical(checkpoint$key, cache_key))
    if (stale) {
      message("Discarding IPO2 checkpoint left by a run with different files/search space.")
      unlink(checkpoint_path)
    } else {
      message(sprintf(
        "Resuming from the checkpoint of an interrupted run (score %.3f). Delete %s to start fresh instead.",
        checkpoint$score, checkpoint_path
      ))
      search_space$cwParam <- checkpoint$cwParam
    }
  }

  optimum <- IPO2::optimXCMS(
    files = subset_files,
    cwParam = search_space$cwParam,
    optimVars = search_space$optimVars,
    upper = search_space$upper,
    lower = search_space$lower,
    algorithm = "NLOPT_LN_NELDERMEAD",
    verbose = TRUE
  )

  centwave_param <- IPO2:::getCentWaveParams(
    par = optimum$solution,
    optimVars = search_space$optimVars,
    customParam = IPO2:::cw2customParam(search_space$cwParam)
  )

  write_keyed_cache(centwave_param, params_path, key_path, cache_key)

  # nloptr only reports the final result, not a per-iteration trace.
  result_summary <- stats::setNames(as.list(optimum$solution), search_space$optimVars)
  result_summary$objective <- -optimum$objective # optimPP() minimizes -score
  result_summary$iterations <- optimum$iterations
  result_summary$status <- optimum$status
  result_summary$message <- optimum$message

  saveRDS(result_summary, file.path(out_dir, "ipo_history.rds"))
  write.csv(as.data.frame(result_summary), file.path(out_dir, "ipo_history.csv"), row.names = FALSE)

  unlink(checkpoint_path)

  message(sprintf("Saved optimized params to: %s", params_path))

  centwave_param
}

#' Read files (centroiding profile-mode ones) and run findChromPeaks().
#'
#' @param filepaths mzML file paths.
#' @param centwave_param xcms::CentWaveParam.
#' @param spectrum_modes "profile"/"centroid"/NA per file; NULL = all NA.
#' @return An XCMSnExp with peaks picked.
pick_peaks <- function(filepaths, centwave_param, spectrum_modes = NULL) {
  if (is.null(spectrum_modes)) {
    spectrum_modes <- rep(NA_character_, length(filepaths))
  }

  message(sprintf("Reading %d file(s) for peak picking...", length(filepaths)))
  raw_data <- read_raw_data(filepaths, spectrum_modes)

  message("Running findChromPeaks()...")
  xcms::findChromPeaks(raw_data, param = centwave_param, BPPARAM = bp_workers())
}

#' `pick_peaks()` with an on-disk cache, so a resumed run skips batches
#' already picked. The cache is reused only if `filepaths`, `centwave_param`
#' and `spectrum_modes` are `identical()` to what it was built from; it's
#' written atomically and an unreadable cache is simply recomputed.
#'
#' @param filepaths,centwave_param,spectrum_modes Passed to `pick_fn()`.
#' @param cache_path Cache file, e.g. `file.path(out_dir, "picked_peaks.rds")`.
#' @param fresh If TRUE, delete any existing cache first.
#' @param pick_fn Called on a cache miss; overridable for tests.
#' @return An XCMSnExp with peaks picked.
pick_peaks_cached <- function(filepaths, centwave_param, spectrum_modes, cache_path,
                               fresh = FALSE, pick_fn = pick_peaks) {
  if (fresh) {
    if (file.exists(cache_path)) {
      message("fresh = TRUE: ignoring cached peak-picking result, recomputing.")
    }
    unlink(cache_path)
  }

  if (file.exists(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) {
      message(sprintf(
        "Cached peak-picking result at %s failed to load (%s) -- recomputing.",
        cache_path, conditionMessage(e)
      ))
      NULL
    })
    if (!is.null(cached) &&
      identical(cached$filepaths, filepaths) &&
      identical(cached$centwave_param, centwave_param) &&
      identical(cached$spectrum_modes, spectrum_modes)) {
      message(sprintf("Using cached peak-picking result: %s", cache_path))
      return(cached$xdata)
    }
    if (!is.null(cached)) {
      message("Cached peak-picking result doesn't match current files/params -- recomputing.")
    }
  }

  xdata <- pick_fn(filepaths, centwave_param, spectrum_modes)

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- paste0(cache_path, ".tmp")
  saveRDS(
    list(filepaths = filepaths, centwave_param = centwave_param, spectrum_modes = spectrum_modes, xdata = xdata),
    tmp_path
  )
  file.rename(tmp_path, cache_path)
  message(sprintf("Cached peak-picking result to: %s", cache_path))

  xdata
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

#' Index of the obiwarp reference file ("center sample"), logged.
#'
#' Mode "qc": the QC chosen by `select_center_sample()`, falling back to
#' xcms's own positional middle file if no QC qualifies (or no
#' `injection_order` is given). Mode "middle": always the positional middle.
#'
#' @param sample_types,injection_order,qc_flagged One value per file.
#' @param mode "qc" or "middle".
#' @return Integer index (ObiwarpParam's centerSample slot only accepts integers).
center_sample_index <- function(sample_types, injection_order = NULL, qc_flagged = NULL, mode = "qc") {
  middle <- as.integer(floor(stats::median(seq_along(sample_types))))
  if (mode == "middle") {
    message(sprintf("Obiwarp reference: file %d, xcms's positional middle (center_sample = middle).", middle))
    return(middle)
  }
  center <- if (!is.null(injection_order)) select_center_sample(sample_types, injection_order, qc_flagged) else NULL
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

#' Obiwarp-align a group against one reference file, log each file's
#' outcome and flag unusually large shifts.
#'
#' @param xdata XCMSnExp with peaks picked (possibly several combined with c()).
#' @param sample_types `sample_type` per file, in xdata order.
#' @param obiwarp_param Fixed obiwarp settings (`build_obiwarp_param()`).
#' @param injection_order,qc_flagged Per file, for `select_center_sample()`.
#'   `injection_order` must be the real chronological rank, not row order.
#' @param center_sample_mode "qc" (`select_center_sample()`) or "middle"
#'   (xcms's positional middle file).
#' @param n_workers Workers for `robust_adjust_rtime()`; each holds a full
#'   copy of `xdata`.
#' @param out_dir If given, alignment_log.csv is written there.
#' @param batches Batch per file, for `flag_alignment_shifts()`.
#' @return list(xdata = aligned XCMSnExp; kept_idx = input indices of the
#'   files it contains; log = the alignment log, with shift flags). Callers
#'   must filter their other per-file vectors by `kept_idx`.
align_group <- function(xdata, sample_types, obiwarp_param, injection_order = NULL,
                        qc_flagged = NULL, center_sample_mode = "qc",
                        n_workers = default_worker_count(), out_dir = NULL, batches = NULL) {
  obiwarp_param@centerSample <- center_sample_index(sample_types, injection_order, qc_flagged, center_sample_mode)

  align_result <- robust_adjust_rtime(xdata, obiwarp_param, n_workers = n_workers)
  align_result$log <- flag_alignment_shifts(align_result$log, batches)
  shift_flagged <- which(align_result$log$shift_flagged)
  if (length(shift_flagged) > 0) {
    message(sprintf(
      "WARNING: %d file(s) needed a retention-time shift more than %gx their batch's typical maximum -- kept, but check them (alignment_log.csv, shift_flagged): %s",
      length(shift_flagged), ALIGNMENT_SHIFT_FACTOR,
      paste(sprintf(
        "%s (%.0f s vs batch %.0f s)", align_result$log$file[shift_flagged],
        align_result$log$max_shift_s[shift_flagged], align_result$log$shift_reference_s[shift_flagged]
      ), collapse = ", ")
    ))
  }

  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    log_path <- file.path(out_dir, "alignment_log.csv")
    write.csv(align_result$log, log_path, row.names = FALSE)
    message(sprintf("Saved per-file alignment outcome (aligned/excluded + reason) to: %s", log_path))
  }
  n_excluded <- sum(align_result$log$status == "excluded")
  if (n_excluded > 0) {
    message(sprintf(
      "WARNING: %d file(s) excluded from this group's alignment/feature table due to obiwarp failures -- see alignment_log.csv for which and why.",
      n_excluded
    ))
  }

  align_result
}

#' Group aligned peaks into features and fill gaps.
#'
#' - Grouping is by `sample_type` with `minFraction = 0.2` (xcms default
#'   0.5), so features specific to some study samples aren't dropped;
#'   filtering is a later stage.
#' - Blanks get an NA group, so blanks alone can't create a feature; they
#'   still join and get filled for every feature that forms.
#'
#' @param xdata Aligned XCMSnExp (`align_group()`).
#' @param sample_types `sample_type` per file, in xdata order.
#' @param density_bounds list(bw, binSize) (`run_density_optimization()`);
#'   NULL = xcms defaults.
#' @param n_workers Workers for fillChromPeaks().
#' @return Grouped, filled XCMSnExp.
correspond_and_fill <- function(xdata, sample_types, density_bounds = NULL, n_workers = default_worker_count()) {
  # NA groups don't count towards minFraction (xcms tables them out).
  density_groups <- ifelse(sample_types == "Blank", NA_character_, sample_types)
  density_param <- do.call(xcms::PeakDensityParam, c(
    list(sampleGroups = density_groups, minFraction = CORRESPONDENCE_MIN_FRACTION),
    density_bounds
  ))

  # groupChromPeaks() has no parallel option for XCMSnExp.
  message("Running groupChromPeaks()...")
  xdata <- xcms::groupChromPeaks(xdata, param = density_param)

  message("Running fillChromPeaks()...")
  xcms::fillChromPeaks(xdata, param = xcms::ChromPeakAreaParam(), BPPARAM = bp_workers(n_workers))
}

#' Feature table: feature definitions, detected/filled counts, and one
#' intensity column per sample.
#'
#' @param xdata Output of `correspond_and_fill()`.
#' @param sample_names Column name per file, in xdata order.
#' @param sample_types `sample_type` per file, in xdata order.
#' @return data.frame, one row per feature.
build_feature_table <- function(xdata, sample_names, sample_types) {
  feature_defs <- as.data.frame(xcms::featureDefinitions(xdata))
  feature_defs$peakidx <- NULL

  # Feature IDs (FT0001, ...) are row names; keep them as a column.
  feature_defs <- cbind(feature = rownames(feature_defs), feature_defs)

  feature_values <- xcms::featureValues(xdata, value = "into")
  detected <- feature_detected_matrix(xdata)
  filled <- !is.na(feature_values) & !detected
  # xcms counts, per sample type, the files with a detected peak in each
  # feature, but blanks have no correspondence group (correspond_and_fill()),
  # so it gives them no column. Same count, for blanks:
  if (any(sample_types == "Blank")) {
    feature_defs$Blank <- rowSums(detected[, sample_types == "Blank", drop = FALSE])
  }
  feature_defs$n_detected <- rowSums(detected)
  feature_defs$n_filled <- rowSums(filled)

  result <- cbind(feature_defs, stats::setNames(as.data.frame(feature_values), sample_names))
  # Kept for save_peak_picking_outputs() and the per-sample summary, so
  # neither has to recompute featureValues() over the whole table.
  attr(result, "detected") <- stats::setNames(as.data.frame(detected), sample_names)
  attr(result, "sample_counts") <- data.frame(n_detected = colSums(detected), n_filled = colSums(filled))
  result
}

#' TRUE where a feature value is a detected peak, FALSE where it was
#' gap-filled or is missing.
#'
#' @param xdata Output of `correspond_and_fill()`.
#' @return Logical matrix, features x files.
feature_detected_matrix <- function(xdata) {
  !is.na(xcms::featureValues(xdata, value = "into", filled = FALSE))
}

#' Write a group's outputs: peaks/xdata.rds, peaks/peak_table.csv (with
#' sample_name, is_filled, ms_level and feature columns added),
#' feature_table.csv and feature_table_detected.csv.
#'
#' @param xdata Output of `correspond_and_fill()`.
#' @param feature_table `build_feature_table()` result.
#' @param out_dir Group's output directory.
#' @param sample_names Same vector given to `build_feature_table()`.
save_peak_picking_outputs <- function(xdata, feature_table, out_dir, sample_names) {
  peaks_dir <- file.path(out_dir, "peaks")
  dir.create(peaks_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(xdata, file.path(peaks_dir, "xdata.rds"))

  peak_table <- as.data.frame(xcms::chromPeaks(xdata))
  peak_table$sample_name <- sample_names[peak_table$sample]

  peak_data <- as.data.frame(xcms::chromPeakData(xdata))
  peak_table$is_filled <- peak_data$is_filled
  peak_table$ms_level <- peak_data$ms_level

  # Each peak belongs to at most one feature.
  feature_defs <- xcms::featureDefinitions(xdata)
  peak_table$feature <- NA_character_
  peak_table$feature[unlist(feature_defs$peakidx)] <- rep(rownames(feature_defs), lengths(feature_defs$peakidx))

  write.csv(peak_table, file.path(peaks_dir, "peak_table.csv"), row.names = FALSE)

  write.csv(feature_table, file.path(out_dir, "feature_table.csv"), row.names = FALSE)

  write.csv(
    cbind(feature = feature_table$feature, attr(feature_table, "detected")),
    file.path(out_dir, "feature_table_detected.csv"),
    row.names = FALSE
  )

  message(sprintf(
    "Saved %d peaks and %d aligned features to: %s",
    nrow(peak_table), nrow(feature_table), out_dir
  ))
}

# --- Bioconductor setup (kept last, see file header) ---
#
# IPO2 here is gitlab.com/CarlBrunius/IPO2 (Nelder-Mead via nloptr), not the
# unrelated github.com/wmoldham/IPO2. Install with
# renv::install("gitlab::CarlBrunius/IPO2") plus nloptr, which it needs but
# doesn't declare.

# IPO2 calls xcms functions unqualified, which only works with xcms attached.
library(xcms)

# Patched IPO2 optimPP(): IPO2 reads files with no centroiding step, so
# profile data is centroided here when run_ipo_optimization() sets the
# xcms_pipeline.centroid_ipo_input option. Also checkpoints the best score
# so far, so an interrupted search restarts from it (nloptr can't resume).
patched_optimPP <- function(x0, files, optimVars, customParam, verbose = TRUE) {
  if (verbose) cat("\nParameter values:", x0, "\n")

  cwParam <- getCentWaveParams(par = x0, optimVars = optimVars, customParam = customParam)

  raw_data <- readMSData(files = files, mode = "onDisk")
  if (isTRUE(getOption("xcms_pipeline.centroid_ipo_input", FALSE))) {
    raw_data <- pickPeaks(raw_data)
  }
  xchr <- findChromPeaks(raw_data, param = cwParam)

  xset <- as(xchr, "xcmsSet")
  score <- suppressMessages(IPO2:::calcPPS(xset, "IPO")[5])

  if (verbose) cat("\nIPO score:", score, "\n")

  checkpoint_path <- getOption("xcms_pipeline.ipo_checkpoint_path")
  if (!is.null(checkpoint_path) && is.finite(score)) {
    best_so_far <- if (file.exists(checkpoint_path)) readRDS(checkpoint_path)$score else -Inf
    if (score > best_so_far) {
      saveRDS(
        list(cwParam = cwParam, score = score, key = getOption("xcms_pipeline.ipo_checkpoint_key")),
        checkpoint_path
      )
    }
  }

  -score
}
environment(patched_optimPP) <- asNamespace("IPO2")
assignInNamespace("optimPP", patched_optimPP, ns = "IPO2")
