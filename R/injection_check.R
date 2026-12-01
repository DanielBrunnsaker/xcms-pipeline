# Failed-injection check: catches gross failures (missed injections, empty
# vials) by peak count, before alignment and gap filling would turn them
# into columns of background values in the feature table.
#
# Rule, per batch:
#   reference = 75th percentile of peak count over study samples + sQC
#   a study sample fails if its peak count < 25% of the reference,
#   an sQC or ltQC if < 50%
#
# - QCs are held to a stricter threshold: every injection of a QC is the
#   same material, so a healthy one sits near the reference, and a bad QC
#   would distort drift correction downstream. Study samples vary for real,
#   and losing one can't be undone, so only outright failures are removed.
# - ltQC (a different plasma) is checked but doesn't set the reference.
#   Since the samples set it, a batch where every QC failed is still caught.
# - Blanks aren't checked: early cleanup blanks carry atypical signal.
# - 75th percentile: failures only go low, so it stays among healthy files
#   unless >75% of the batch failed.
# - A fixed fraction rather than a z/MAD cut-off removes nothing when every
#   file is healthy.
# - injection_sensitivity() shows, per sample type, how many files fail at
#   0.6-1.4x its threshold; if that count moves, the failures aren't a
#   separate group.
#
# Paper wording: "Within each analytical batch, a reference peak count was
# defined as the 75th percentile of the peak counts of the study samples and
# sQCs. Study samples with fewer than 25%, and QC injections (sQC and ltQC)
# with fewer than 50%, of this reference were considered failed injections
# and excluded prior to alignment."

# Tunable settings. Changing them changes which files are excluded; they are
# recorded in each run's run_info file.
# Fail below this fraction of the batch reference, per sample type. Only
# these types are checked.
INJECTION_THRESHOLDS <- c(Sample = 0.25, sQC = 0.5, ltQC = 0.5)
INJECTION_REFERENCE_QUANTILE <- 0.75 # batch reference = this quantile of Sample + sQC
INJECTION_MIN_REFERENCE <- 3 # Sample + sQC files a batch needs for a reference
INJECTION_REFERENCE_TYPES <- c("Sample", "sQC")
INJECTION_SENSITIVITY_FACTORS <- c(0.6, 0.8, 1, 1.2, 1.4) # x each type's threshold

#' "Sample 25%, sQC 50%, ltQC 50%", for logs and run_info.
#' @param thresholds Named thresholds (fractions).
format_thresholds <- function(thresholds) {
  paste(sprintf("%s %g%%", names(thresholds), 100 * thresholds), collapse = ", ")
}

#' Apply the failed-injection rule (see file header) to one group.
#'
#' @param sheet Sample sheet rows (needs `sample_type`, `batch`).
#' @param peak_count Picked peak count per file, same order as `sheet`.
#' @param thresholds Named by sample type: fail below this fraction of the
#'   batch reference. Types not named aren't checked.
#' @param ref_quantile Quantile of Sample/sQC peak counts used as reference.
#' @param min_reference Minimum Sample/sQC files a batch needs for a reference.
#' @return data.frame, one row per file, with peak_count, batch_reference,
#'   ratio, status ("passed"/"failed"/"not evaluated"/"not checked"), reason,
#'   and the file's threshold (NA if not checked).
check_injections <- function(sheet, peak_count, thresholds = INJECTION_THRESHOLDS,
                             ref_quantile = INJECTION_REFERENCE_QUANTILE,
                             min_reference = INJECTION_MIN_REFERENCE) {
  stopifnot(length(peak_count) == nrow(sheet))
  sample_types <- sheet$sample_type
  batches <- sheet$batch

  reference <- rep(NA_real_, nrow(sheet))
  n_reference <- rep(0L, nrow(sheet))
  for (b in unique(batches)) {
    in_batch <- batches %in% b
    ref_idx <- which(in_batch & sample_types %in% INJECTION_REFERENCE_TYPES)
    n_reference[in_batch] <- length(ref_idx)
    if (length(ref_idx) >= min_reference) {
      reference[in_batch] <- stats::quantile(peak_count[ref_idx], ref_quantile, names = FALSE)
    }
  }

  checked <- sample_types %in% names(thresholds)
  threshold <- unname(thresholds[sample_types]) # NA where not checked
  evaluated <- checked & !is.na(reference) & reference > 0
  ratio <- ifelse(evaluated, peak_count / reference, NA_real_)
  failed <- evaluated & ratio < threshold

  status <- ifelse(!checked, "not checked", ifelse(!evaluated, "not evaluated", ifelse(failed, "failed", "passed")))
  reason <- rep(NA_character_, nrow(sheet))
  reason[failed] <- sprintf(
    "failed injection: %d peaks = %.0f%% of batch reference %.0f (below %.0f%%)",
    as.integer(peak_count[failed]), 100 * ratio[failed], reference[failed], 100 * threshold[failed]
  )
  reason[!checked] <- sprintf("not checked (%s)", sample_types[!checked])
  no_ref <- checked & !evaluated
  reason[no_ref] <- sprintf(
    "not evaluated: batch has %d Sample/sQC file(s), need %d for a reference",
    n_reference[no_ref], min_reference
  )

  id_cols <- intersect(c("filepath", "sample_label", "injection_order"), names(sheet))
  result <- data.frame(
    sheet[, id_cols, drop = FALSE],
    batch = batches,
    sample_type = sample_types,
    peak_count = peak_count,
    batch_reference = reference,
    n_reference = n_reference,
    ratio = ratio,
    status = status,
    reason = reason,
    threshold = threshold,
    stringsAsFactors = FALSE
  )
  rownames(result) <- NULL
  result
}

#' Per sample type, how many of the given rows would fail at
#' INJECTION_SENSITIVITY_FACTORS x that type's threshold.
#'
#' @param result `check_injections()` result, or a row subset of it.
#' @return data.frame(sample_type, threshold, n_failed).
injection_sensitivity <- function(result) {
  evaluated <- result$status %in% c("passed", "failed")
  rows <- lapply(unique(result$sample_type[evaluated]), function(type) {
    idx <- evaluated & result$sample_type == type
    thresholds <- result$threshold[idx][1] * INJECTION_SENSITIVITY_FACTORS
    data.frame(
      sample_type = type,
      threshold = thresholds,
      n_failed = vapply(thresholds, function(t) sum(result$ratio[idx] < t), integer(1)),
      stringsAsFactors = FALSE
    )
  })
  if (length(rows) == 0) {
    return(data.frame(sample_type = character(0), threshold = numeric(0), n_failed = integer(0)))
  }
  do.call(rbind, rows)
}

#' Batches where every checked file of a QC type failed, leaving no QC for
#' downstream batch correction.
#'
#' @param result `check_injections()` result.
#' @return data.frame(batch, sample_type), possibly empty.
batches_without_qc <- function(result) {
  rows <- list()
  for (type in c("sQC", "ltQC")) {
    for (b in unique(result$batch[result$sample_type == type])) {
      idx <- which(result$batch %in% b & result$sample_type == type & result$status %in% c("passed", "failed"))
      if (length(idx) > 0 && all(result$status[idx] == "failed")) {
        rows[[length(rows) + 1]] <- data.frame(batch = b, sample_type = type, stringsAsFactors = FALSE)
      }
    }
  }
  if (length(rows) == 0) data.frame(batch = character(0), sample_type = character(0)) else do.call(rbind, rows)
}

#' Log a `check_injections()` result: failures, unevaluated files, the
#' sensitivity table, and batches left without QC.
#'
#' @param result `check_injections()` result.
#' @param label Name for the log (e.g. the group).
report_injection_check <- function(result, label) {
  failed <- result$status == "failed"
  n_eval <- sum(result$status %in% c("passed", "failed"))
  checked <- !is.na(result$threshold)
  thresholds <- result$threshold[checked][!duplicated(result$sample_type[checked])]
  names(thresholds) <- unique(result$sample_type[checked])

  message(sprintf(
    "Injection check (%s): %d of %d evaluated file(s) failed (thresholds: %s of batch reference).",
    label, sum(failed), n_eval, format_thresholds(thresholds)
  ))
  for (type in names(thresholds)) {
    n_type <- sum(failed & result$sample_type == type)
    if (n_type > 0) message(sprintf("  %s: %d failed", type, n_type))
  }
  if (any(failed)) {
    ids <- if (is.null(result$sample_label)) basename(result$filepath) else result$sample_label
    message("  Failed: ", paste(sprintf(
      "%s (%s, %.0f%%)", ids[failed], result$batch[failed], 100 * result$ratio[failed]
    ), collapse = ", "))
  }

  n_not_eval <- sum(result$status == "not evaluated")
  if (n_not_eval > 0) {
    message(sprintf(
      "  WARNING: %d file(s) not evaluated -- their batch has too few Sample/sQC files for a reference (batches: %s).",
      n_not_eval, paste(unique(result$batch[result$status == "not evaluated"]), collapse = ", ")
    ))
  }

  sens <- injection_sensitivity(result)
  for (type in unique(sens$sample_type)) {
    type_sens <- sens[sens$sample_type == type, ]
    message(sprintf("  Threshold sensitivity, %s (files that would fail): ", type), paste(
      sprintf("%.0f%%: %d", 100 * type_sens$threshold, type_sens$n_failed), collapse = ", "
    ))
    if (length(unique(type_sens$n_failed)) > 1) {
      message(sprintf(paste0(
        "  WARNING: the number of failed %s files changes with the threshold -- failed injections don't ",
        "form a clearly separate group here. Check the `ratio` column of injection_check.csv before ",
        "trusting the exclusion."
      ), type))
    }
  }

  no_qc <- batches_without_qc(result)
  if (nrow(no_qc) > 0) {
    message(
      "  WARNING: every ", paste(sprintf("%s in batch %s", no_qc$sample_type, no_qc$batch), collapse = ", every "),
      " failed -- these batches have no QC anchor left for downstream batch correction."
    )
  }
  invisible(result)
}

#' Per-file picked peak count of an XCMSnExp, in file order.
#' @param xdata XCMSnExp with peaks picked.
peak_counts_per_file <- function(xdata) {
  tabulate(xcms::chromPeaks(xdata)[, "sample"], nbins = length(xcms::fileNames(xdata)))
}

#' Write injection_check.csv and injection_check_sensitivity.csv to `out_dir`.
write_injection_check <- function(result, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, "injection_check.csv")
  write.csv(result, path, row.names = FALSE)
  write.csv(injection_sensitivity(result), file.path(out_dir, "injection_check_sensitivity.csv"), row.names = FALSE)
  message(sprintf("  Per-file injection check written to: %s", path))
}

#' Up to `n_per_batch` study samples per batch, spread across injection
#' order: the peak-count reference for check_qc_quality.R.
#'
#' @param sheet Sample sheet rows for one group.
#' @param n_per_batch Max samples per batch.
select_reference_samples <- function(sheet, n_per_batch = 10) {
  samples <- sheet[sheet$sample_type %in% "Sample", , drop = FALSE]
  picked <- lapply(split(seq_len(nrow(samples)), samples$batch), function(idx) {
    idx <- idx[order(samples$injection_order[idx])]
    idx[spread_indices(length(idx), n_per_batch)]
  })
  samples[sort(unlist(picked, use.names = FALSE)), , drop = FALSE]
}
