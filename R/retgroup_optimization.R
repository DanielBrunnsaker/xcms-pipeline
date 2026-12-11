# Peak-density grouping search (bw, binSize) with the legacy IPO package
# (IPO2 only covers centWave), on aligned QC files. IPO's score assumes
# repeated injections of one sample, so ltQC (the same material study-wide)
# is used first, sQC (pooled per batch) only as a fallback; with too few
# QCs, the method's fixed `density` values are used. `minfrac` 0.8 is for the
# search's scoring only; only bw and binSize are adopted.

# IPO's starting ranges: bw in multiples of the QC peaks' median width, mzwid
# in Da. IPO's defaults (22-38 s, 0.015-0.035 Da) suit older HPLC methods
# (DEVELOPMENT.md).
RETGROUP_BW_FACTORS <- c(0.5, 2)
RETGROUP_MZWID <- c(0.005, 0.015)

#' IPO's starting ranges for bw and mzwid, from the QC peaks' median width (s).
retgroup_start_ranges <- function(peak_width) {
  list(bw = round(RETGROUP_BW_FACTORS * peak_width, 2), mzwid = RETGROUP_MZWID)
}

#' One row per IPO search round: ranges searched, best setting and its
#' scores. `returned` marks the round IPO returns (the one before the first
#' round that doesn't raise both GS and RCS).
#'
#' @param result `IPO::optimizeRetGroup()`'s result.
retgroup_history_table <- function(result) {
  rounds <- Filter(function(x) is.list(x) && !is.null(x$target_value), result)
  range_of <- function(r, name) {
    x <- r$params$to_optimize[[name]]
    if (length(x) == 2) x else c(NA_real_, NA_real_)
  }
  rows <- lapply(seq_along(rounds), function(i) {
    r <- rounds[[i]]
    tv <- r$target_value
    data.frame(
      round = i,
      bw_from = range_of(r, "bw")[1], bw_to = range_of(r, "bw")[2],
      mzwid_from = range_of(r, "mzwid")[1], mzwid_to = range_of(r, "mzwid")[2],
      bw = r$best_settings$bw, mzwid = r$best_settings$mzwid,
      good_groups = tv$good_groups, bad_groups = tv$bad_groups, GS = tv$GS, RCS = tv$RCS
    )
  })
  out <- do.call(rbind, rows)
  final <- result$best_settings
  out$returned <- FALSE
  hit <- which(out$bw == final$bw & out$mzwid == final$mzwid)
  if (length(hit) > 0) out$returned[hit[1]] <- TRUE
  out
}

#' Log how many batches of a group have a non-flagged sQC/ltQC.
report_qc_batch_coverage <- function(group_sheet) {
  qc_flagged <- qc_flags(group_sheet[["qc_flagged"]], nrow(group_sheet))

  all_batches <- sort(unique(group_sheet$batch))

  for (qc_type in c("sQC", "ltQC")) {
    covered_batches <- sort(unique(group_sheet$batch[group_sheet$sample_type == qc_type & !qc_flagged]))
    missing_batches <- setdiff(all_batches, covered_batches)

    message(sprintf(
      "%s batch coverage: %d/%d batches have at least one non-flagged file.",
      qc_type, length(covered_batches), length(all_batches)
    ))
    if (length(missing_batches) > 0) {
      # message(): warnings only print after the whole group loop.
      message(sprintf(
        "WARNING: %s has no non-flagged files at all for %d batch(es): %s -- if %s ends up used for retention-time/correspondence optimization, these batches won't be represented in that search (still aligned using the group's shared params, just not part of what tuned them).",
        qc_type, length(missing_batches), paste(missing_batches, collapse = ", "), qc_type
      ))
    }
  }
}

#' QC files for the grouping search: ltQC if it has `min_qc` non-flagged
#' files, else sQC; up to `n_per_batch` per batch, spread across injection
#' order, to keep a large study's cost down.
#'
#' @param sample_types `sample_type` per file.
#' @param batches Batch per file (NULL = one batch).
#' @param injection_order Per file (NULL = input order).
#' @param qc_flagged Per file; NULL/NA = not flagged.
#' @param min_qc,n_per_batch Minimum usable files; maximum files per batch.
#' @return list(idx, type); NULL if neither QC type has `min_qc` files.
select_retgroup_qc_idx <- function(sample_types, batches = NULL, injection_order = NULL,
                                    qc_flagged = NULL, min_qc = 2, n_per_batch = 5) {
  if (is.null(batches)) {
    batches <- rep("__all__", length(sample_types))
  }
  if (is.null(injection_order)) {
    injection_order <- seq_along(sample_types)
  }
  qc_flagged <- qc_flags(qc_flagged, length(sample_types))

  spread_per_batch <- function(idx) {
    picked <- unlist(lapply(split(idx, batches[idx]), function(batch_idx) {
      batch_idx <- batch_idx[order(injection_order[batch_idx])]
      batch_idx[spread_indices(length(batch_idx), n_per_batch)]
    }), use.names = FALSE)
    sort(picked)
  }

  for (type in c("ltQC", "sQC")) {
    idx <- which(sample_types == type & !qc_flagged)
    if (length(idx) >= min_qc) {
      return(list(idx = spread_per_batch(idx), type = type))
    }
  }
  NULL
}

#' Compact fingerprint of a chromPeaks() matrix (per-sample count and column
#' sums) for cache keys; one row per sample.
peak_fingerprint <- function(chrom_peaks) {
  cols <- intersect(c("mz", "rt", "into", "maxo"), colnames(chrom_peaks))
  sample <- chrom_peaks[, "sample"]
  cbind(
    n = as.numeric(table(factor(sample, levels = sort(unique(sample))))),
    rowsum(chrom_peaks[, cols, drop = FALSE], sample)
  )
}

#' Make IPO accept retcorMethod = "none", its documented no-alignment mode:
#' IPO 1.38's checkRetGroupSetParams() has no parameter list for it and fails
#' ("object 'quantitative_parameters' not found"). Wraps that check only,
#' which runs in this process (not IPO's workers). Idempotent.
patch_ipo_retgroup_check <- function() {
  ns <- asNamespace("IPO")
  if (isTRUE(attr(ns$checkRetGroupSetParams, "patched_for_none"))) {
    return(invisible())
  }
  original <- ns$checkRetGroupSetParams
  patched <- function(params) {
    if (identical(params$retcorMethod, "none")) {
      return(checkParams(params, c("minfrac", "minsamp", "bw", "mzwid", "max"), character(0), "sleep"))
    }
    original(params)
  }
  environment(patched) <- list2env(list(original = original), parent = ns)
  attr(patched, "patched_for_none") <- TRUE
  utils::assignInNamespace("checkRetGroupSetParams", patched, ns = "IPO")
  invisible()
}

#' Tune peak-density grouping with IPO for one group, cached. Without enough
#' usable QCs, returns the fixed `fallback` values.
#'
#' @param xdata Aligned XCMSnExp for the whole group.
#' @param out_dir Group's output directory.
#' @param sample_types,batches,injection_order,qc_flagged Per file; see
#'   `select_retgroup_qc_idx()`.
#' @param n_slaves Workers for IPO.
#' @param min_qc,n_per_batch See `select_retgroup_qc_idx()`.
#' @param fresh If TRUE, discard any cached result first.
#' @param fallback The instrument config's `density`; NULL = none.
#' @return list(bw, binSize) for xcms::PeakDensityParam().
run_density_optimization <- function(xdata, out_dir, sample_types, batches = NULL, injection_order = NULL,
                                     qc_flagged = NULL,
                                     n_slaves = default_worker_count(),
                                     min_qc = 2, n_per_batch = 5, fresh = FALSE, fallback = NULL) {
  params_path <- file.path(out_dir, "density_params.rds")
  key_path <- file.path(out_dir, "density_params_key.rds")
  history_path <- file.path(out_dir, "density_history.rds")

  if (fresh) {
    if (file.exists(params_path)) {
      message("fresh = TRUE: ignoring cached grouping result, re-optimizing from scratch.")
    }
    unlink(c(params_path, key_path))
  }

  qc_selection <- select_retgroup_qc_idx(
    sample_types, batches, injection_order, qc_flagged, min_qc, n_per_batch
  )
  if (is.null(qc_selection)) {
    if (is.null(fallback)) {
      stop(sprintf(paste(
        "Fewer than %d usable sQC and ltQC files to tune grouping parameters on, and no fixed",
        "`density` values for this instrument/column/polarity in R/instrument_params.R."
      ), min_qc), call. = FALSE)
    }
    message(sprintf(
      "WARNING: fewer than %d usable sQC and ltQC files in this group -- not tuning; using the fixed `density` values from R/instrument_params.R.",
      min_qc
    ))
    density <- fallback[c("bw", "binSize")]
    # Keyed, so a later run with enough QCs tunes instead of reusing this.
    write_keyed_cache(density, params_path, key_path, list(fixed = fallback))
    unlink(history_path)
    return(density)
  }
  qc_idx <- qc_selection$idx
  qc_xdata <- xcms::filterFile(xdata, file = qc_idx, keepAdjustedRtime = TRUE)

  qc_peaks <- xcms::chromPeaks(qc_xdata)
  start_ranges <- retgroup_start_ranges(stats::median(qc_peaks[, "rtmax"] - qc_peaks[, "rtmin"]))

  cache_key <- list(
    qc_files = xcms::fileNames(qc_xdata),
    peaks = peak_fingerprint(qc_peaks),
    start = start_ranges
  )
  cached <- read_keyed_cache(params_path, key_path, cache_key, "grouping params")
  if (!is.null(cached)) {
    return(cached)
  }
  unlink(c(params_path, key_path))

  if (!requireNamespace("IPO", quietly = TRUE)) {
    stop(
      "IPO package not installed (needed for run_density_optimization()) -- ",
      "see docker/install_packages.R.",
      call. = FALSE
    )
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (qc_selection$type == "sQC") {
    message(sprintf(
      "WARNING: fewer than %d non-flagged ltQC files; tuning grouping on sQC instead. sQCs are pooled per batch, so they differ between batches and the tuning is less reliable.",
      min_qc
    ))
  }

  effective_batches <- if (is.null(batches)) rep("__all__", length(sample_types)) else batches
  message(sprintf(
    "Restricting grouping search to %d aligned QC file(s) across %d batch(es) (up to %d/batch, out of %d %s file(s) total)...",
    length(qc_idx), length(unique(effective_batches[qc_idx])),
    n_per_batch, sum(sample_types == qc_selection$type, na.rm = TRUE), qc_selection$type
  ))

  message("Converting to legacy xcmsSet for IPO::optimizeRetGroup()...")
  xset <- as(qc_xdata, "xcmsSet")
  xcms::sampclass(xset) <- sample_types[qc_idx]

  # "none": the files are already aligned; IPO only regroups them.
  patch_ipo_retgroup_check()
  starting_params <- IPO::getDefaultRetGroupStartingParams("none")
  starting_params$minfrac <- 0.8
  starting_params$bw <- start_ranges$bw
  starting_params$mzwid <- start_ranges$mzwid
  message(sprintf(
    "IPO's starting ranges: bw %g-%g s (%g-%gx the QC peaks' median width), mzwid %g-%g Da.",
    start_ranges$bw[1], start_ranges$bw[2], RETGROUP_BW_FACTORS[1], RETGROUP_BW_FACTORS[2],
    start_ranges$mzwid[1], start_ranges$mzwid[2]
  ))

  message("Running IPO::optimizeRetGroup() (peak-density grouping search, no alignment)...")
  result <- IPO::optimizeRetGroup(
    xset = xset,
    params = starting_params,
    nSlaves = n_slaves,
    subdir = NULL,
    plot = FALSE
  )

  best <- result$best_settings
  density <- list(bw = best$bw, binSize = best$mzwid)

  write_keyed_cache(density, params_path, key_path, cache_key)
  saveRDS(result, history_path)
  utils::write.csv(retgroup_history_table(result), sub("\\.rds$", ".csv", history_path), row.names = FALSE)

  message(sprintf("Saved optimized grouping params (bw %.3g, binSize %.3g) to: %s", density$bw, density$binSize, params_path))

  density
}
