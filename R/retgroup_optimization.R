# Peak-density grouping parameter search (bw, binSize) on obiwarp-aligned QC
# files, using the legacy Bioconductor `IPO` package (IPO2 only covers
# centWave).
#
# - obiwarp itself isn't tuned. IPO can only tune it through xcms's legacy
#   obiwarp, which always cuts files at their first scan-time gap (> 5x the
#   median scan interval; no setting turns this off). MRT files have a
#   lockmass gap every 30 s, the first right after scan 1, so every IPO trial
#   aligned only each file's first 0.1 s and the tuning had no effect.
#   obiwarp runs with fixed settings instead (R/instrument_params.R, else
#   xcms's defaults). Design choice and alternatives: DEVELOPMENT.md,
#   "Design decisions"; revisit if alignment turns out poor on real data.
# - Runs on QC files only: IPO scores "one peak per injection of the same
#   sample", which only measures grouping quality on repeated injections of
#   one sample. A group with too few usable QCs gets the method's fixed
#   values from R/instrument_params.R instead (no tuning on study samples).
# - ltQC first: it's the same material across the whole study. sQCs are
#   pooled per batch, so they differ between batches, and IPO's score would
#   count compounds missing from some batches' pools as grouping errors.
#   sQC only as a fallback, and never pooled with ltQC.
# - `minfrac` is fixed at 0.8 for the search's scoring only; the final table
#   uses correspond_and_fill()'s minFraction = 0.2. Only bw and binSize are
#   adopted.

# IPO's starting ranges for the grouping search. Its defaults (bw 22-38 s,
# mzwid 0.015-0.035 Da) are for older HPLC methods; on OPTIMA HILIC_POS
# (6-s peaks) IPO returned their lower corner (DEVELOPMENT.md). bw starts at
# these multiples of the QC peaks' median width; IPO moves the range on from
# there as usual.
RETGROUP_BW_FACTORS <- c(0.5, 2)
RETGROUP_MZWID <- c(0.005, 0.015)

#' IPO's starting ranges for bw and mzwid.
#'
#' @param peak_width Median width (rtmax - rtmin, s) of the QC peaks.
retgroup_start_ranges <- function(peak_width) {
  list(bw = round(RETGROUP_BW_FACTORS * peak_width, 2), mzwid = RETGROUP_MZWID)
}

#' One row per IPO search round: the ranges it searched, the round's best
#' setting, and that setting's scores (good and bad groups, GS, RCS). IPO
#' stops at the first round that doesn't raise both GS and RCS and returns
#' the round before; `returned` marks it.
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

#' Log how many batches have at least one non-flagged sQC/ltQC. Diagnostic
#' only, so coverage gaps are visible before alignment runs.
#'
#' @param group_sheet Sample sheet rows for one group (not pre-filtered).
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
      # message(), not warning(): warnings are only printed after the whole
      # group loop finishes.
      message(sprintf(
        "WARNING: %s has no non-flagged files at all for %d batch(es): %s -- if %s ends up used for retention-time/correspondence optimization, these batches won't be represented in that search (still aligned using the group's shared params, just not part of what tuned them).",
        qc_type, length(missing_batches), paste(missing_batches, collapse = ", "), qc_type
      ))
    }
  }
}

#' Pick the QC files for the grouping search: the first QC type with at
#' least `min_qc` non-flagged files, in the order `qc_type` (if forced), ltQC,
#' sQC, then up to `n_per_batch` per batch spread across injection order.
#' Batches without that type simply aren't represented. Every search
#' evaluation regroups all files passed in, so subsampling keeps a large
#' study's cost down while still covering every batch.
#'
#' @param sample_types `sample_type` per file.
#' @param batches Batch per file (NULL = one batch).
#' @param injection_order Per file (NULL = input order).
#' @param qc_flagged Per file; NULL/NA = not flagged.
#' @param qc_type Prefer "sQC" or "ltQC" (case-insensitive); NULL = automatic.
#' @param min_qc Minimum non-flagged files for a type to be usable.
#' @param n_per_batch Max files kept per batch.
#' @return list(idx, type, forced), forced = TRUE if `qc_type` was used;
#'   NULL if neither QC type has `min_qc` files.
select_retgroup_qc_idx <- function(sample_types, batches = NULL, injection_order = NULL,
                                    qc_flagged = NULL, qc_type = NULL, min_qc = 2, n_per_batch = 5) {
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

  forced_type <- NULL
  if (!is.null(qc_type)) {
    canonical <- c(sqc = "sQC", ltqc = "ltQC")
    key <- tolower(qc_type)
    if (!key %in% names(canonical)) {
      stop(sprintf('qc_type must be "sQC" or "ltQC" (got "%s").', qc_type), call. = FALSE)
    }
    forced_type <- canonical[[key]]
  }

  for (type in unique(c(forced_type, "ltQC", "sQC"))) {
    idx <- which(sample_types == type & !qc_flagged)
    if (length(idx) >= min_qc) {
      return(list(idx = spread_per_batch(idx), type = type, forced = identical(type, forced_type)))
    }
  }
  NULL
}

#' Compact fingerprint of a chromPeaks() matrix (per-sample peak count and
#' column sums) for cache keys; the full matrix can be hundreds of MB.
#'
#' @param chrom_peaks Matrix from `xcms::chromPeaks()`.
#' @return A matrix, one row per sample.
peak_fingerprint <- function(chrom_peaks) {
  cols <- intersect(c("mz", "rt", "into", "maxo"), colnames(chrom_peaks))
  sample <- chrom_peaks[, "sample"]
  cbind(
    n = as.numeric(table(factor(sample, levels = sort(unique(sample))))),
    rowsum(chrom_peaks[, cols, drop = FALSE], sample)
  )
}

#' Make IPO accept retcorMethod = "none", its documented no-alignment mode.
#' IPO 1.38's checkRetGroupSetParams() only defines its parameter lists for
#' "obiwarp" and "loess", so "none" fails with "object
#' 'quantitative_parameters' not found". The wrapper checks "none" against
#' the grouping parameters alone and leaves the other methods to IPO. Only
#' optimizeRetGroup() calls the check, in this process, so IPO's worker
#' processes don't need it. Safe to call repeatedly.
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

#' Run IPO's peak-density grouping search for one group, cached to
#' `density_params.rds` (recomputed if the QC files or their aligned peaks
#' change). Without enough usable QCs, returns the fixed `fallback` values.
#'
#' @param xdata Aligned XCMSnExp for the whole group (align_group()).
#' @param out_dir Group's output directory.
#' @param sample_types `sample_type` per file in `xdata`.
#' @param batches,injection_order Per file; passed to `select_retgroup_qc_idx()`.
#' @param qc_flagged Per file; flagged QCs are left out of the search.
#' @param qc_type Force "sQC" or "ltQC"; NULL = automatic.
#' @param n_slaves Workers for IPO's own parallel::makeCluster().
#' @param min_qc,n_per_batch See `select_retgroup_qc_idx()`.
#' @param fresh If TRUE, discard any cached result first.
#' @param fallback The instrument config's `alignment$density`
#'   (R/instrument_params.R), used when there are too few QCs; NULL = none.
#' @return list(bw, binSize) for xcms::PeakDensityParam().
run_density_optimization <- function(xdata, out_dir, sample_types, batches = NULL, injection_order = NULL,
                                     qc_flagged = NULL, qc_type = NULL,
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
    sample_types, batches, injection_order, qc_flagged, qc_type, min_qc, n_per_batch
  )
  if (is.null(qc_selection)) {
    if (is.null(fallback)) {
      stop(sprintf(paste(
        "Fewer than %d usable sQC and ltQC files to tune grouping parameters on, and no fixed",
        "`alignment$density` values for this instrument/column/polarity in R/instrument_params.R."
      ), min_qc), call. = FALSE)
    }
    message(sprintf(
      "WARNING: fewer than %d usable sQC and ltQC files in this group -- not tuning; using the fixed `alignment$density` values from R/instrument_params.R.",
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

  # What the cached result depends on: the QC files, their aligned peaks,
  # and where IPO's search starts.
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
  if (qc_selection$forced) {
    message(sprintf("qc_type forced to %s for grouping optimization.", qc_selection$type))
  } else if (!is.null(qc_type)) {
    message(sprintf(
      "WARNING: qc_type forced to %s, but fewer than %d non-flagged %s files -- using %s instead.",
      qc_type, min_qc, qc_type, qc_selection$type
    ))
  }
  if (qc_selection$type == "sQC" && is.null(qc_type)) {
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
