# Failed-injection check: catches gross failures (missed injections, empty
# vials) by peak count, before alignment and gap filling would turn them
# into columns of background values in the feature table.
#
# Rule, per batch:
#   reference = 75th percentile of peak count over study samples + sQC
#   a Sample, sQC or ltQC fails if its peak count < 25% of the reference
#
# - ltQC (a different plasma) is checked but doesn't set the reference.
#   Since the samples set it, a batch where every QC failed is still caught.
# - Blanks aren't checked: early cleanup blanks carry atypical signal.
# - 75th percentile: failures only go low, so it stays among healthy files
#   unless >75% of the batch failed.
# - A fixed fraction rather than a z/MAD cut-off removes nothing when every
#   file is healthy.
# - injection_sensitivity() shows how many files fail at 15-35%; if that
#   count moves, the failures aren't a separate group.
#
# Paper wording: "Within each analytical batch, injections (study samples,
# sQC and ltQC) with fewer than 25% of the 75th-percentile peak count of the
# batch's study samples and sQCs were considered failed injections and
# excluded prior to alignment."

# Tunable settings. Changing them changes which files are excluded; they are
# recorded in each run's run_info file.
INJECTION_THRESHOLD <- 0.25 # fail below this fraction of the batch reference
INJECTION_REFERENCE_QUANTILE <- 0.75 # batch reference = this quantile of Sample + sQC
INJECTION_MIN_REFERENCE <- 3 # Sample + sQC files a batch needs for a reference
INJECTION_REFERENCE_TYPES <- c("Sample", "sQC")
INJECTION_CHECKED_TYPES <- c("Sample", "sQC", "ltQC")
INJECTION_SENSITIVITY_THRESHOLDS <- c(0.15, 0.20, 0.25, 0.30, 0.35)

#' Apply the failed-injection rule (see file header) to one group.
#'
#' @param sheet Sample sheet rows (needs `sample_type`, `batch`).
#' @param peak_count Picked peak count per file, same order as `sheet`.
#' @param threshold Fail below this fraction of the batch reference.
#' @param ref_quantile Quantile of Sample/sQC peak counts used as reference.
#' @param min_reference Minimum Sample/sQC files a batch needs for a reference.
#' @return data.frame, one row per file, with peak_count, batch_reference,
#'   ratio, status ("passed"/"failed"/"not evaluated"/"not checked"), reason.
check_injections <- function(sheet, peak_count, threshold = INJECTION_THRESHOLD,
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

  checked <- sample_types %in% INJECTION_CHECKED_TYPES
  evaluated <- checked & !is.na(reference) & reference > 0
  ratio <- ifelse(evaluated, peak_count / reference, NA_real_)
  failed <- evaluated & ratio < threshold

  status <- ifelse(!checked, "not checked", ifelse(!evaluated, "not evaluated", ifelse(failed, "failed", "passed")))
  reason <- rep(NA_character_, nrow(sheet))
  reason[failed] <- sprintf(
    "failed injection: %d peaks = %.0f%% of batch reference %.0f (below %.0f%%)",
    as.integer(peak_count[failed]), 100 * ratio[failed], reference[failed], 100 * threshold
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
    stringsAsFactors = FALSE
  )
  rownames(result) <- NULL
  result$threshold <- threshold
  result
}

#' How many of the given rows would fail at each candidate threshold.
#'
#' @param result `check_injections()` result, or a row subset of it.
#' @return data.frame(threshold, n_failed).
injection_sensitivity <- function(result) {
  thresholds <- sort(unique(c(INJECTION_SENSITIVITY_THRESHOLDS, result$threshold)))
  evaluated <- result$status %in% c("passed", "failed")
  data.frame(
    threshold = thresholds,
    n_failed = vapply(thresholds, function(t) sum(evaluated & result$ratio < t), integer(1))
  )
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
  threshold <- result$threshold[1]
  failed <- result$status == "failed"
  n_eval <- sum(result$status %in% c("passed", "failed"))

  message(sprintf(
    "Injection check (%s): %d of %d evaluated file(s) failed (threshold %.0f%% of batch reference).",
    label, sum(failed), n_eval, 100 * threshold
  ))
  for (type in INJECTION_CHECKED_TYPES) {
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
  message("  Threshold sensitivity (files that would fail): ", paste(
    sprintf("%.0f%%: %d", 100 * sens$threshold, sens$n_failed), collapse = ", "
  ))
  if (length(unique(sens$n_failed)) > 1) {
    message(
      "  WARNING: the number of failed files changes with the threshold -- failed injections don't ",
      "form a clearly separate group here. Check the `ratio` column of injection_check.csv before ",
      "trusting the exclusion."
    )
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
