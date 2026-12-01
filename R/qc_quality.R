# QC injection check, run before IPO so a failed QC is never used to tune
# parameters.

#' Secondary QC check: flag files whose aligned feature count is below
#' `fraction` x the median of their sample type (sQC and ltQC are different
#' matrices), over the whole group or within their batch when the batch has
#' at least `min_batch` counted files of that type. NA counts are ignored.
#'
#' @param counts Aligned feature count per file (NA = not aligned).
#' @param sample_types,batches Per file.
#' @return list(flagged = logical per file, thresholds = group-level
#'   threshold per sample type).
flag_low_feature_counts <- function(counts, sample_types, batches, fraction = 0.3, min_batch = 2) {
  counted <- which(!is.na(counts))
  low_threshold <- function(idx) fraction * stats::median(counts[idx])

  thresholds <- vapply(split(counted, sample_types[counted]), low_threshold, numeric(1))
  flagged <- !is.na(counts) & counts < unname(thresholds[sample_types])
  for (idx in split(counted, paste(batches, sample_types)[counted])) {
    if (length(idx) >= min_batch) {
      flagged[idx] <- flagged[idx] | counts[idx] < low_threshold(idx)
    }
  }
  list(flagged = flagged, thresholds = thresholds)
}

#' Flag faulty QC injections in one group. Peaks are picked with the
#' instrument's starting centWave params, without gap filling.
#'
#' - Primary: the failed-injection rule (R/injection_check.R). A spread of
#'   study samples (`reference_sheet`) is picked too, so a batch where every
#'   QC failed is still caught against its samples.
#' - Secondary, more lenient: aligned feature count, per sample_type against
#'   the group and batch median. A QC whose peaks don't match its peers is a
#'   poor anchor for later correction. A QC obiwarp can't align is flagged.
#'
#' @param qc_sheet Sample sheet rows for the QCs to check.
#' @param reference_sheet Study samples used only as reference; NULL = none.
#' @param thresholds Failed-injection thresholds per sample type (fraction of
#'   batch reference).
#' @param aligned_min_fraction_of_median Threshold for the feature-count check.
#' @param min_batch_qc Minimum QCs of a type for a per-batch feature threshold.
#' @return data.frame, one row per QC, with peak_ratio, aligned_feature_count,
#'   peak_flagged, feature_flagged, flagged, reason. Attributes `thresholds`,
#'   `feature_threshold`, `injection_check` (full result incl. reference rows).
check_qc_quality <- function(qc_sheet, reference_sheet = NULL, thresholds = INJECTION_THRESHOLDS,
                              aligned_min_fraction_of_median = 0.3, min_batch_qc = 2) {
  n_qc <- nrow(qc_sheet)
  check_sheet <- if (is.null(reference_sheet)) qc_sheet else rbind(qc_sheet, reference_sheet)
  message(sprintf(
    "Reading %d QC file(s) + %d reference sample(s) for quality check...",
    n_qc, nrow(check_sheet) - n_qc
  ))
  raw_data <- read_raw_data(check_sheet$filepath, get_spectrum_modes(check_sheet))

  instrument <- group_instrument(qc_sheet)
  instrument_config <- get_instrument_params(instrument, qc_sheet$column[1], qc_sheet$polarity[1])
  # Instrument starting values when configured, else xcms defaults.
  centwave_param <- if (!is.null(instrument_config)) {
    message("Using instrument-specific centWave params for quality check.")
    build_centwave_param(instrument_config$starting_values)
  } else {
    xcms::CentWaveParam()
  }

  message("Running findChromPeaks() for quality check...")
  xdata <- xcms::findChromPeaks(raw_data, param = centwave_param, BPPARAM = bp_workers())

  peak_count <- tabulate(xcms::chromPeaks(xdata)[, "sample"], nbins = nrow(check_sheet))
  injection <- check_injections(check_sheet, peak_count, thresholds = thresholds)
  qc_rows <- seq_len(n_qc)
  raw_peak_count <- peak_count[qc_rows]
  # Zero peaks always fails (and would crash obiwarp), even without a reference.
  peak_flagged <- injection$status[qc_rows] == "failed" | raw_peak_count == 0

  # Secondary check: align and group the QCs that passed, count features.
  aligned_feature_count <- rep(NA_real_, n_qc)
  alignment_failed <- rep(FALSE, n_qc)
  alignment_reason <- rep(NA_character_, n_qc)
  align_idx <- which(!peak_flagged)
  if (length(align_idx) >= 2) {
    xdata_qc <- xcms::filterFile(xdata, file = align_idx)
    sheet_qc <- qc_sheet[align_idx, , drop = FALSE]

    obiwarp_param <- xcms::ObiwarpParam()
    obiwarp_param@centerSample <- center_sample_index(sheet_qc$sample_type, sheet_qc$injection_order)

    message("Aligning QC files (per file, against the median-time QC)...")
    align_result <- tryCatch(
      robust_adjust_rtime(xdata_qc, obiwarp_param, n_workers = 4),
      error = function(e) {
        message(sprintf(
          "QC alignment failed for every file (%s) -- aligned-feature-count check unavailable for this group.",
          conditionMessage(e)
        ))
        NULL
      }
    )

    if (!is.null(align_result)) {
      excluded <- align_result$log$status == "excluded"
      alignment_failed[align_idx[excluded]] <- TRUE
      alignment_reason[align_idx[excluded]] <- align_result$log$reason[excluded]

      aligned_idx <- align_idx[align_result$kept_idx]
      xdata_aligned <- xcms::groupChromPeaks(
        align_result$xdata,
        param = xcms::PeakDensityParam(sampleGroups = qc_sheet$sample_type[aligned_idx])
      )
      feature_vals <- xcms::featureValues(xdata_aligned, value = "into")
      aligned_feature_count[aligned_idx] <- colSums(!is.na(feature_vals))
    }
  } else {
    message("Fewer than 2 QC files passed the peak-count check -- aligned-feature-count check unavailable.")
  }

  sample_types <- qc_sheet$sample_type
  batches <- qc_sheet$batch
  feature_check <- flag_low_feature_counts(
    aligned_feature_count, sample_types, batches, aligned_min_fraction_of_median, min_batch_qc
  )
  feature_flag <- feature_check$flagged | alignment_failed

  reason <- rep(NA_character_, n_qc)
  reason[feature_flag] <- "low aligned feature count"
  reason[alignment_failed] <- sprintf("obiwarp alignment failed: %s", alignment_reason[alignment_failed])
  reason[peak_flagged] <- ifelse(
    raw_peak_count[peak_flagged] == 0,
    "no chromatographic peaks detected (failed injection)",
    injection$reason[qc_rows][peak_flagged]
  )

  result <- data.frame(
    filepath = qc_sheet$filepath,
    sample_label = qc_sheet$sample_label,
    batch = batches,
    sample_type = sample_types,
    injection_order = qc_sheet$injection_order,
    raw_peak_count = raw_peak_count,
    batch_reference = injection$batch_reference[qc_rows],
    peak_ratio = injection$ratio[qc_rows],
    aligned_feature_count = aligned_feature_count,
    peak_flagged = peak_flagged,
    feature_flagged = feature_flag,
    flagged = peak_flagged | feature_flag,
    reason = reason,
    stringsAsFactors = FALSE
  )
  attr(result, "thresholds") <- thresholds
  attr(result, "feature_threshold") <- feature_check$thresholds
  attr(result, "injection_check") <- injection
  result
}

#' Color + alpha as an "rgba(r,g,b,a)" string (plotly-safe).
to_rgba <- function(color, alpha) {
  rgb <- grDevices::col2rgb(color)
  sprintf("rgba(%d,%d,%d,%.2f)", rgb[1], rgb[2], rgb[3], alpha)
}

#' Plotly bar chart of one QC metric against injection order, colored by
#' batch, flagged files faded, one threshold line per named threshold.
#'
#' - X is `injection_order`, which is unique; QC names can repeat within a
#'   batch and would collide as categories.
#' - One trace with per-bar colors (one trace per batch misaligns bars);
#'   invisible per-batch traces provide the legend.
#'
#' @param values,flagged,batches,reasons,sample_types,labels,injection_order
#'   Per-file vectors, same order.
#' @param thresholds Named thresholds to draw as horizontal lines.
#' @param title,ylab Plot title and y-axis label.
#' @return A plotly htmlwidget.
plot_qc_metric <- function(values, flagged, batches, reasons, sample_types, thresholds,
                            labels, injection_order, title, ylab) {
  unique_batches <- sort(unique(batches))
  batch_colors <- stats::setNames(
    grDevices::hcl.colors(length(unique_batches), palette = "Dynamic"), unique_batches
  )

  bar_colors <- mapply(
    function(b, f) to_rgba(batch_colors[[b]], if (f) 0.3 else 1), batches, flagged
  )
  status <- ifelse(flagged, sprintf("Flagged (%s)", reasons), "Passed")
  hover <- sprintf(
    "%s<br>Batch: %s<br>Type: %s<br>Injection order: %d<br>%s: %.4g<br>%s",
    labels, batches, sample_types, injection_order, ylab, values, status
  )

  # plot_ly() drops NA bars entirely; draw them at 0 (hover still says NA).
  plot_values <- ifelse(is.na(values), 0, values)

  p <- plotly::plot_ly(
    x = injection_order, y = plot_values, type = "bar",
    marker = list(color = bar_colors, line = list(width = 0)),
    text = hover, hoverinfo = "text", showlegend = FALSE
  )

  # Legend-only traces, one per batch.
  for (b in unique_batches) {
    p <- plotly::add_trace(
      p, x = injection_order[1], y = 0, type = "bar", name = b,
      marker = list(color = to_rgba(batch_colors[[b]], 1)),
      visible = "legendonly", hoverinfo = "skip", showlegend = TRUE
    )
  }

  # Skip NA thresholds (a type with no usable files).
  threshold_types <- names(thresholds)[!is.na(thresholds)]

  plotly::layout(
    p,
    title = title,
    xaxis = list(title = "Injection order", type = "linear"),
    yaxis = list(title = ylab),
    shapes = lapply(threshold_types, function(type) {
      list(
        type = "line", x0 = 0, x1 = 1, xref = "paper",
        y0 = thresholds[[type]], y1 = thresholds[[type]], line = list(dash = "dash", color = "gray")
      )
    }),
    annotations = lapply(threshold_types, function(type) {
      list(
        x = 1, y = thresholds[[type]], xref = "paper", yref = "y",
        text = sprintf("%s threshold = %.3g", type, thresholds[[type]]),
        showarrow = FALSE, xanchor = "right", yanchor = "bottom",
        font = list(size = 10, color = "gray")
      )
    })
  )
}

#' The failed-injection thresholds of the QC types present, one line per
#' distinct value: c("sQC/ltQC failed-injection" = 0.5).
peak_ratio_thresholds <- function(thresholds, sample_types) {
  thresholds <- thresholds[intersect(names(thresholds), sample_types)]
  values <- unique(thresholds)
  stats::setNames(values, vapply(values, function(v) {
    paste(paste(names(thresholds)[thresholds == v], collapse = "/"), "failed-injection")
  }, character(1)))
}

#' Write the QC report: per group, a peak-count-ratio chart and an
#' aligned-feature-count chart.
#'
#' @param results_by_group Named list of `check_qc_quality()` results.
#' @param out_path HTML file to write.
generate_qc_report <- function(results_by_group, out_path) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  plots <- list()
  for (group_name in names(results_by_group)) {
    result <- results_by_group[[group_name]]

    plots[[length(plots) + 1]] <- plot_qc_metric(
      result$peak_ratio, result$flagged, result$batch, result$reason, result$sample_type,
      peak_ratio_thresholds(attr(result, "thresholds"), result$sample_type),
      result$sample_label, result$injection_order,
      sprintf("%s — Peak count relative to batch reference (75th pct of samples + sQC)", group_name),
      "Peak count / batch reference"
    )
    plots[[length(plots) + 1]] <- plot_qc_metric(
      result$aligned_feature_count, result$flagged, result$batch, result$reason, result$sample_type,
      attr(result, "feature_threshold"),
      result$sample_label, result$injection_order,
      sprintf("%s — Aligned feature count", group_name), "Feature count"
    )
  }

  htmltools::save_html(htmltools::tagList(plots), out_path)
  message(sprintf("Saved QC quality report to: %s", out_path))
}
