# Signal diagnostics per method and batch, for scripts/check_signal.R:
# - the noise floor, to set centWave's intensity cutoffs (`noise`,
#   `prefilter`) per method from data rather than by guess;
# - sensitivity and noise per batch, to tell a batch that is low because
#   the instrument gave less signal from one that is low for another reason.
# IPO2 doesn't tune the intensity cutoffs: its score can't judge them (see
# DEVELOPMENT.md).

#' Files to read per batch: up to `qc_per_batch` non-flagged ltQCs and as
#' many sQCs, spread over the batch, its middle blank, and its middle flagged
#' QC (sQC or ltQC), if any.
#' - ltQC is the same material in every batch, so its signal is the clean
#'   comparison between batches.
#' - sQC is a pool of the batch's own samples, so it's what to judge the
#'   intensity cutoffs against (ltQCs can run more concentrated).
#' - The flagged one shows why it was flagged: low signal with a normal
#'   noise floor is an empty vial; a high noise floor is noise.
#'
#' @param group_sheet Sample sheet rows for one column x polarity group.
#' @param qc_per_batch Files per QC type per batch.
#' @return Those rows, in injection order, with `qc_flagged` filled in.
select_signal_files <- function(group_sheet, qc_per_batch = 2) {
  sheet <- group_sheet[order(group_sheet$injection_order), , drop = FALSE]
  sheet$qc_flagged <- qc_flags(sheet[["qc_flagged"]], nrow(sheet))
  flagged <- sheet$qc_flagged
  picked <- lapply(split(seq_len(nrow(sheet)), sheet$batch), function(idx) {
    spread <- function(type) {
      qc <- idx[sheet$sample_type[idx] == type & !flagged[idx]]
      qc[spread_indices(length(qc), qc_per_batch)]
    }
    bad_qc <- idx[sheet$sample_type[idx] %in% c("sQC", "ltQC") & flagged[idx]]
    blank <- idx[sheet$sample_type[idx] == "Blank"]
    c(
      spread("ltQC"), spread("sQC"),
      bad_qc[ceiling(length(bad_qc) / 2)],
      blank[ceiling(length(blank) / 2)]
    )
  })
  sheet[sort(unlist(picked, use.names = FALSE)), , drop = FALSE]
}

#' "sQC", "sQC (flagged)", "Blank", ... per file.
#'
#' @param files Rows with sample_type and qc_flagged.
signal_file_role <- function(files) {
  paste0(files$sample_type, ifelse(qc_flags(files[["qc_flagged"]], nrow(files)), " (flagged)", ""))
}

#' Summary of one file's MS1 centroid intensities. Self-contained (base and
#' stats only): it runs on parallel workers.
#'
#' - noise_mode: the most common centroid intensity (on a log scale). Most
#'   centroids are usually noise, so this approximates the noise floor
#'   (unless the data was centroided with an intensity threshold: then it
#'   sits at that threshold).
#' - pct_below_noise: centroids centWave ignores (`noise`).
#' - pct_above_prefilter: centroids at or above the `prefilter` intensity.
#'
#' @param intensities List of numeric vectors, one per scan (centroided).
#' @param noise centWave `noise`.
#' @param prefilter_int Intensity part of centWave `prefilter`.
#' @return One-row data.frame.
summarise_centroids <- function(intensities, noise, prefilter_int) {
  all_int <- unlist(intensities, use.names = FALSE)
  all_int <- all_int[!is.na(all_int) & all_int > 0]
  if (length(all_int) < 2) {
    q <- rep(NA_real_, 5)
    mode <- NA_real_
  } else {
    q <- stats::quantile(all_int, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)
    d <- stats::density(log10(all_int))
    mode <- 10^d$x[which.max(d$y)]
  }
  data.frame(
    n_scans = length(intensities),
    centroids_per_scan = if (length(intensities) > 0) stats::median(lengths(intensities)) else NA_real_,
    median_scan_signal = if (length(intensities) > 0) stats::median(vapply(intensities, sum, numeric(1))) else NA_real_,
    noise_mode = mode,
    q05 = q[1], q25 = q[2], q50 = q[3], q75 = q[4], q95 = q[5],
    pct_below_noise = if (length(all_int) > 0) 100 * mean(all_int < noise) else NA_real_,
    pct_above_prefilter = if (length(all_int) > 0) 100 * mean(all_int >= prefilter_int) else NA_real_
  )
}

#' Per sample type (flagged QCs separately): median over files of each
#' centroid summary.
#'
#' @param files Per-file summaries with `sample_type` and `qc_flagged`.
summarise_signal_by_type <- function(files) {
  cols <- c("noise_mode", "q05", "q25", "q50", "q75", "q95", "pct_below_noise", "pct_above_prefilter")
  role <- signal_file_role(files)
  rows <- lapply(split(seq_len(nrow(files)), role), function(i) {
    f <- files[i, , drop = FALSE]
    data.frame(
      sample_type = role[i[1]], files = nrow(f),
      as.list(vapply(cols, function(col) stats::median(f[[col]], na.rm = TRUE), numeric(1)))
    )
  })
  do.call(rbind, rows)
}

#' Per batch, in injection order: ltQC and sQC signal, each relative to the
#' study's median non-flagged QC of the same type; noise floors of the QCs,
#' the blank and the flagged QC (its signal also relative to its own type);
#' and (if step 3 has run) the study samples' medians from sample_qc.csv.
#'
#' Notes: "low signal" below half the study's signal (ltQC, else sQC: ltQC
#' is the same material in every batch); "high noise" for a blank noise
#' floor over twice the median blank's; "no usable QC" when every QC read in
#' the batch was flagged.
#'
#' @param files Per-file summaries with batch, sample_type, qc_flagged,
#'   injection_order.
#' @param sample_qc sample_qc.csv contents, or NULL.
#' @return data.frame, one row per batch.
summarise_signal_by_batch <- function(files, sample_qc = NULL) {
  med <- function(x) if (length(x) == 0 || all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  flagged <- qc_flags(files[["qc_flagged"]], nrow(files))
  good <- function(type) files$sample_type == type & !flagged
  is_bad_qc <- files$sample_type %in% c("sQC", "ltQC") & flagged
  is_blank <- files$sample_type == "Blank"
  # Each QC file's signal relative to the study's median non-flagged QC of
  # its own type (NA for other types).
  study_signal <- c(ltQC = med(files$median_scan_signal[good("ltQC")]), sQC = med(files$median_scan_signal[good("sQC")]))
  rel <- files$median_scan_signal / unname(study_signal[files$sample_type])
  batches <- unique(files$batch[order(files$injection_order)])
  per_batch <- function(values, rows) vapply(batches, function(b) med(values[rows & files$batch == b]), numeric(1))

  out <- data.frame(
    batch = batches,
    ltqc_signal_rel = per_batch(rel, good("ltQC")),
    sqc_signal_rel = per_batch(rel, good("sQC")),
    ltqc_noise_mode = per_batch(files$noise_mode, good("ltQC")),
    sqc_noise_mode = per_batch(files$noise_mode, good("sQC")),
    blank_noise_mode = per_batch(files$noise_mode, is_blank),
    flagged_qc_signal_rel = per_batch(rel, is_bad_qc),
    flagged_qc_noise_mode = per_batch(files$noise_mode, is_bad_qc),
    row.names = NULL
  )

  if (!is.null(sample_qc)) {
    samples <- sample_qc[sample_qc$sample_type == "Sample", , drop = FALSE]
    for (col in intersect(c("peak_count", "median_peak_width_s", "max_shift_s", "pct_filled"), names(samples))) {
      out[[paste0("sample_", col)]] <- vapply(out$batch, function(b) med(as.numeric(samples[[col]][samples$batch == b])), numeric(1))
    }
  }

  study_noise <- med(out$blank_noise_mode)
  signal <- ifelse(is.na(out$ltqc_signal_rel), out$sqc_signal_rel, out$ltqc_signal_rel)
  low_signal <- !is.na(signal) & signal < 0.5
  high_noise <- !is.na(out$blank_noise_mode) & !is.na(study_noise) & out$blank_noise_mode > 2 * study_noise
  n_good <- vapply(batches, function(b) sum((good("ltQC") | good("sQC")) & files$batch == b), integer(1))
  no_qc <- n_good == 0 & vapply(batches, function(b) any(is_bad_qc & files$batch == b), logical(1))
  notes <- cbind(
    ifelse(low_signal, "low signal", NA), ifelse(high_noise, "high noise", NA), ifelse(no_qc, "no usable QC", NA)
  )
  out$note <- apply(notes, 1, function(n) paste(stats::na.omit(n), collapse = ", "))
  out
}

#' Rounded data.frame printed as text lines.
#'
#' @param df data.frame.
#' @param digits Significant digits for numeric columns.
format_signal_table <- function(df, digits = 3) {
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], signif, digits = digits)
  old <- options(width = 250)
  on.exit(options(old))
  utils::capture.output(print(df, row.names = FALSE))
}
