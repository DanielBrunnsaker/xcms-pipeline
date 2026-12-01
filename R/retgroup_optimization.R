# Retention-time alignment + correspondence parameter search, using the
# legacy Bioconductor `IPO` package (IPO2 only covers centWave).
#
# - Runs on QC files only: IPO scores "one peak per injection of the same
#   sample", which only measures alignment quality on repeated injections of
#   one sample. A group with too few usable QCs gets the method's fixed
#   values from R/instrument_params.R instead (no tuning on study samples).
# - sQC and ltQC are never pooled: they're different matrices, each
#   consistent with itself but not with each other.
# - `minfrac` is fixed at 0.8 for the search's scoring only; the final table
#   uses align_and_correspond()'s minFraction = 0.2. Only the obiwarp and
#   density bw/binSize settings are adopted.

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

#' Pick the QC files for the retgroup search: the first QC type with at
#' least `min_qc` non-flagged files, in the order `qc_type` (if forced), sQC,
#' ltQC, then up to `n_per_batch` per batch spread across injection order.
#' Batches without that type simply aren't represented. Every search
#' evaluation re-aligns all files passed in, so subsampling keeps a large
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

  for (type in unique(c(forced_type, "sQC", "ltQC"))) {
    idx <- which(sample_types == type & !qc_flagged)
    if (length(idx) >= min_qc) {
      return(list(idx = spread_per_batch(idx), type = type, forced = identical(type, forced_type)))
    }
  }
  NULL
}

#' IPO's obiwarp reference within the search subset: the file closest to the
#' whole group's median injection order, matching `select_center_sample()`.
#'
#' @param qc_idx Indices of the search subset into the full group.
#' @param injection_order Full group's injection_order (NULL = input order).
#' @return 1-based index into `qc_idx`.
retgroup_center_in_subset <- function(qc_idx, injection_order) {
  if (is.null(injection_order)) {
    return(as.integer(ceiling(length(qc_idx) / 2)))
  }
  target <- stats::median(injection_order, na.rm = TRUE)
  which.min(abs(injection_order[qc_idx] - target))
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

#' Run IPO's retention-time/correspondence search for one group, cached to
#' `retgroup_params.rds` (recomputed if the QC files or their peaks change).
#' Without enough usable QCs, returns the fixed `fallback` values instead.
#'
#' @param xdata Peak-picked, unaligned XCMSnExp for the whole group.
#' @param out_dir Group's output directory.
#' @param sample_types `sample_type` per file in `xdata`.
#' @param batches,injection_order Per file; passed to `select_retgroup_qc_idx()`.
#' @param qc_flagged Per file; flagged QCs are left out of the search.
#' @param qc_type Force "sQC" or "ltQC"; NULL = automatic.
#' @param n_slaves Workers for IPO's own parallel::makeCluster().
#' @param min_qc,n_per_batch See `select_retgroup_qc_idx()`.
#' @param fresh If TRUE, discard any cached result first.
#' @param fallback The instrument config's `alignment` entry
#'   (R/instrument_params.R), used when there are too few QCs; NULL = none.
#' @return list(obiwarp = ObiwarpParam, density_bounds = list(bw, binSize)).
run_retgroup_optimization <- function(xdata, out_dir, sample_types, batches = NULL, injection_order = NULL,
                                       qc_flagged = NULL, qc_type = NULL,
                                       n_slaves = default_worker_count(),
                                       min_qc = 2, n_per_batch = 5, fresh = FALSE, fallback = NULL) {
  params_path <- file.path(out_dir, "retgroup_params.rds")
  key_path <- file.path(out_dir, "retgroup_params_key.rds")

  if (fresh) {
    if (file.exists(params_path)) {
      message("fresh = TRUE: ignoring cached retention-time/correspondence result, re-optimizing from scratch.")
    }
    unlink(c(params_path, key_path))
  }

  qc_selection <- select_retgroup_qc_idx(
    sample_types, batches, injection_order, qc_flagged, qc_type, min_qc, n_per_batch
  )
  if (is.null(qc_selection)) {
    if (is.null(fallback)) {
      stop(sprintf(paste(
        "Fewer than %d usable sQC and ltQC files to tune retention-time/correspondence parameters on, and no",
        "fixed `alignment` values for this instrument/column/polarity in R/instrument_params.R."
      ), min_qc), call. = FALSE)
    }
    message(sprintf(
      "WARNING: fewer than %d usable sQC and ltQC files in this group -- not tuning; using the fixed `alignment` values from R/instrument_params.R.",
      min_qc
    ))
    retgroup_params <- build_alignment_params(fallback)
    # Keyed, so a later run with enough QCs tunes instead of reusing this.
    write_keyed_cache(retgroup_params, params_path, key_path, list(fixed = fallback))
    unlink(file.path(out_dir, "retgroup_history.rds"))
    return(retgroup_params)
  }
  qc_idx <- qc_selection$idx
  qc_xdata <- xcms::filterFile(xdata, file = qc_idx)
  center_in_subset <- retgroup_center_in_subset(qc_idx, injection_order)

  # What the cached result depends on: QC files, their peaks, the reference.
  cache_key <- list(
    qc_files = xcms::fileNames(qc_xdata),
    peaks = peak_fingerprint(xcms::chromPeaks(qc_xdata)),
    center = center_in_subset
  )
  cached <- read_keyed_cache(params_path, key_path, cache_key, "retention-time/correspondence params")
  if (!is.null(cached)) {
    return(cached)
  }
  unlink(c(params_path, key_path))

  if (!requireNamespace("IPO", quietly = TRUE)) {
    stop(
      "IPO package not installed (needed for run_retgroup_optimization()) -- ",
      "see docker/install_packages.R.",
      call. = FALSE
    )
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (qc_selection$forced) {
    message(sprintf("qc_type forced to %s for retention-time/correspondence optimization.", qc_selection$type))
  } else if (!is.null(qc_type)) {
    message(sprintf(
      "WARNING: qc_type forced to %s, but fewer than %d non-flagged %s files -- using %s instead.",
      qc_type, min_qc, qc_type, qc_selection$type
    ))
  }
  if (qc_selection$type == "ltQC" && is.null(qc_type)) {
    message(sprintf(
      "Fewer than %d non-flagged sQC files; using ltQC instead (not pooled with sQC) for retention-time/correspondence optimization.",
      min_qc
    ))
  }

  effective_batches <- if (is.null(batches)) rep("__all__", length(sample_types)) else batches
  message(sprintf(
    "Restricting retention-time/correspondence search to %d QC file(s) across %d batch(es) (up to %d/batch, out of %d %s file(s) total)...",
    length(qc_idx), length(unique(effective_batches[qc_idx])),
    n_per_batch, sum(sample_types == qc_selection$type, na.rm = TRUE), qc_selection$type
  ))
  qc_sample_types <- sample_types[qc_idx]

  message("Converting to legacy xcmsSet for IPO::optimizeRetGroup()...")
  xset <- as(qc_xdata, "xcmsSet")
  xcms::sampclass(xset) <- qc_sample_types

  retgroup_starting_params <- IPO::getDefaultRetGroupStartingParams()
  retgroup_starting_params$minfrac <- 0.8
  # IPO defaults to the file with the most peaks as reference; use the same
  # kind of reference as the final alignment instead. A scalar `center` is
  # passed to retcor() as a fixed (not optimized) value.
  retgroup_starting_params$center <- center_in_subset
  message(sprintf(
    "Using QC subset file %d (%s) as obiwarp reference for the search -- nearest the group's median injection order.",
    center_in_subset, basename(xcms::fileNames(qc_xdata)[center_in_subset])
  ))

  message("Running IPO::optimizeRetGroup() (retention time + correspondence search)...")
  result <- IPO::optimizeRetGroup(
    xset = xset,
    params = retgroup_starting_params,
    nSlaves = n_slaves,
    subdir = NULL,
    plot = FALSE
  )

  best <- result$best_settings
  retgroup_params <- build_alignment_params(list(
    obiwarp = list(binSize = best$profStep, response = best$response, gapInit = best$gapInit, gapExtend = best$gapExtend),
    density = list(bw = best$bw, binSize = best$mzwid)
  ))

  write_keyed_cache(retgroup_params, params_path, key_path, cache_key)
  saveRDS(result, file.path(out_dir, "retgroup_history.rds"))

  message(sprintf("Saved optimized retention-time/correspondence params to: %s", params_path))

  retgroup_params
}
