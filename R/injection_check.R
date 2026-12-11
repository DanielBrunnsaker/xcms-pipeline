# Failed-injection check: catches gross failures (missed injections, empty
# vials) by peak count, before alignment and gap filling would turn them
# into columns of background values in the feature table.
#
# Rule, per batch:
#   reference = 75th percentile of peak count over study samples + sQC
#   a study sample fails if its peak count < 25% of the reference,
#   an sQC or ltQC if < 35%
#
# - QCs are held to a stricter threshold: every injection of a QC is the
#   same material, so a healthy one sits near the reference (0.8-1.2 in
#   OPTIMA RP_POS), and a bad QC would distort drift correction downstream.
#   The typical QC failure is an empty vial (not refilled between plates):
#   10-27% there, near blank level. The lowest real QCs, in a batch losing
#   signal, were at 42%, and drift correction needs those; 35% sits between.
#   Study samples vary for real, so only outright failures are flagged.
# - ltQC (a different plasma) is checked but doesn't set the reference.
#   Since the samples set it, a batch where every QC failed is still caught.
# - Blanks aren't checked: early cleanup blanks carry atypical signal.
# - 75th percentile: failures only go low, so it stays among healthy files
#   unless >75% of the batch failed.
# - A fixed fraction rather than a z/MAD cut-off removes nothing when every
#   file is healthy.
#
# Used twice: on the QCs before step 3 (check_qc_quality(), so IPO never
# tunes on a failed QC), and on every file in step 3 after peak picking.
#
# Paper wording: "Within each analytical batch, a reference peak count was
# defined as the 75th percentile of the peak counts of the study samples and
# sQCs. Study samples with fewer than 25%, and QC injections (sQC and ltQC)
# with fewer than 35%, of this reference were considered failed injections.
# They were carried through preprocessing without contributing to parameter
# tuning, alignment or feature definition, and excluded from downstream
# analysis."
#
# Kept by default (step 3's injection_check = flag): such a file is never a
# tuning QC or the obiwarp reference, is adjusted (not fitted) by peakGroups,
# and can't make a feature qualify (its peaks still join features, like a
# blank's), so the other files come out as with `exclude`; it gets its own
# (gap-filled) feature values.

# Tunable settings. Changing them changes which files are flagged; they are
# recorded in each run's run_info file.
# Fail below this fraction of the batch reference, per sample type. Only
# these types are checked.
INJECTION_THRESHOLDS <- c(Sample = 0.25, sQC = 0.35, ltQC = 0.35)
INJECTION_REFERENCE_QUANTILE <- 0.75 # batch reference = this quantile of Sample + sQC
INJECTION_MIN_REFERENCE <- 3 # Sample + sQC files a batch needs for a reference
INJECTION_REFERENCE_TYPES <- c("Sample", "sQC")

#' "Sample 25%, sQC 35%, ltQC 35%", for logs and run_info.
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

  id_cols <- intersect(c("filepath", "sample_label", "injection_order", "batch_plate"), names(sheet))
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

#' Plates (`batch_plate`; batches if the sheet has none) where every
#' checked file of a QC type failed, leaving no QC of that type for
#' downstream plate-level correction.
#'
#' @param result `check_injections()` result.
#' @return data.frame(batch_plate, sample_type, n_files), possibly empty.
batch_plates_without_qc <- function(result) {
  units <- if (is.null(result$batch_plate)) result$batch else result$batch_plate
  rows <- list()
  for (type in c("sQC", "ltQC")) {
    for (u in unique(units[result$sample_type == type])) {
      idx <- which(units %in% u & result$sample_type == type & result$status %in% c("passed", "failed"))
      if (length(idx) > 0 && all(result$status[idx] == "failed")) {
        rows[[length(rows) + 1]] <- data.frame(batch_plate = u, sample_type = type, n_files = length(idx), stringsAsFactors = FALSE)
      }
    }
  }
  if (length(rows) == 0) {
    return(data.frame(batch_plate = character(0), sample_type = character(0), n_files = integer(0)))
  }
  do.call(rbind, rows)
}

#' Log a `check_injections()` result: failures, unevaluated files, and
#' batches left without QC.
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

  no_qc <- batch_plates_without_qc(result)
  if (nrow(no_qc) > 0) {
    message(
      "  WARNING: no QC anchor left for downstream plate-level correction: every ",
      paste(sprintf("%s in %s (%d file(s))", no_qc$sample_type, no_qc$batch_plate, no_qc$n_files), collapse = ", every "),
      " failed."
    )
  }
  invisible(result)
}

#' Median width (rtmax - rtmin, s) of each file's picked peaks, in file
#' order; NA for a file without peaks. Plotted against injection order it
#' shows whether chromatography changed over the study (e.g. a column
#' replacement), which is when one global centWave setting stops fitting.
#'
#' @param chrom_peaks Matrix from `xcms::chromPeaks()`.
#' @param n_files Number of files.
median_peak_widths <- function(chrom_peaks, n_files) {
  widths <- chrom_peaks[, "rtmax"] - chrom_peaks[, "rtmin"]
  as.numeric(tapply(widths, factor(chrom_peaks[, "sample"], levels = seq_len(n_files)), stats::median))
}

#' Per-file picked peak count of an XCMSnExp, in file order.
#' @param xdata XCMSnExp with peaks picked.
peak_counts_per_file <- function(xdata) {
  tabulate(xcms::chromPeaks(xdata)[, "sample"], nbins = length(xcms::fileNames(xdata)))
}

#' Write injection_check.csv to `out_dir`.
write_injection_check <- function(result, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, "injection_check.csv")
  write.csv(result, path, row.names = FALSE)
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

#' Flag failed QC injections in one group before step 3: peaks picked with
#' the method's starting centWave values (R/instrument_params.R), then the
#' failed-injection rule, with study samples (`reference_sheet`) in the
#' reference so a batch where every QC failed is still caught.
#'
#' @param qc_sheet Sample sheet rows for the QCs to check.
#' @param reference_sheet Study samples used only as reference; NULL = none.
#' @return data.frame, one row per QC: filepath, sample_label, batch,
#'   sample_type, peak_count, peak_ratio, flagged, reason. Attribute
#'   `injection_check`: check_injections()'s result, reference rows included.
check_qc_quality <- function(qc_sheet, reference_sheet = NULL) {
  check_sheet <- if (is.null(reference_sheet)) qc_sheet else rbind(qc_sheet, reference_sheet)
  config <- get_instrument_params(group_instrument(qc_sheet), qc_sheet$column[1], qc_sheet$polarity[1])
  param <- if (is.null(config)) xcms::CentWaveParam() else build_centwave_param(config$starting_values)
  xdata <- pick_peaks(check_sheet$filepath, param, get_spectrum_modes(check_sheet))

  injection <- check_injections(check_sheet, peak_counts_per_file(xdata))
  qc <- injection[seq_len(nrow(qc_sheet)), , drop = FALSE]
  # Zero peaks always fails, even without a reference.
  no_peaks <- qc$peak_count == 0
  flagged <- qc$status == "failed" | no_peaks
  result <- data.frame(
    filepath = qc_sheet$filepath,
    sample_label = qc_sheet$sample_label,
    batch = qc_sheet$batch,
    sample_type = qc_sheet$sample_type,
    peak_count = qc$peak_count,
    peak_ratio = qc$ratio,
    flagged = flagged,
    reason = ifelse(no_peaks, "no peaks detected (failed injection)", ifelse(flagged, qc$reason, NA_character_)),
    stringsAsFactors = FALSE
  )
  attr(result, "injection_check") <- injection
  result
}
