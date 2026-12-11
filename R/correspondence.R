# Correspondence: grouping aligned peaks into features (peak-density, with
# IPO-tuned bw and binSize, R/retgroup_optimization.R), gap filling, and the
# group's output files.

CORRESPONDENCE_MIN_FRACTION <- 0.2 # a feature needs peaks in this share of some sample type

#' Group aligned peaks into features and fill gaps.
#'
#' - Grouping is by `sample_type` with `minFraction = 0.2` (xcms default
#'   0.5), so features specific to some study samples aren't dropped;
#'   filtering is a later stage.
#' - Blanks and failed injections get an NA group (correspondence_groups()),
#'   so they can't make a feature qualify; they still join and get filled
#'   for every feature that forms.
#'
#' @param xdata Aligned XCMSnExp (`align_group()`).
#' @param sample_types `sample_type` per file, in xdata order.
#' @param density_bounds list(bw, binSize) (`run_density_optimization()`);
#'   NULL = xcms defaults.
#' @param failed Logical per file: failed injection (NULL = none).
#' @param n_workers Workers for fillChromPeaks().
#' @return Grouped, filled XCMSnExp.
correspond_and_fill <- function(xdata, sample_types, density_bounds = NULL, failed = NULL,
                                n_workers = default_worker_count()) {
  density_param <- do.call(xcms::PeakDensityParam, c(
    list(sampleGroups = correspondence_groups(sample_types, failed), minFraction = CORRESPONDENCE_MIN_FRACTION),
    density_bounds
  ))

  # groupChromPeaks() has no parallel option for XCMSnExp.
  message("Running groupChromPeaks()...")
  xdata <- xcms::groupChromPeaks(xdata, param = density_param)

  message("Running fillChromPeaks()...")
  xcms::fillChromPeaks(xdata, param = xcms::ChromPeakAreaParam(), BPPARAM = bp_workers(n_workers))
}

#' Sample groups for peak-density grouping: the sample type, but NA for
#' blanks and failed injections. xcms leaves NA groups out of minFraction
#' and out of its per-type count columns.
#'
#' @param sample_types `sample_type` per file.
#' @param failed Logical per file (NULL/NA = not failed).
correspondence_groups <- function(sample_types, failed = NULL) {
  failed <- qc_flags(failed, length(sample_types))
  ifelse(sample_types == "Blank" | failed, NA_character_, sample_types)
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
  # Kept for save_group_outputs() and the per-sample summary, so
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

#' Write a group's outputs: peaks/xdata.rds (every peak, aligned RTs and
#' features), feature_table.csv and feature_table_detected.csv.
#'
#' @param xdata Output of `correspond_and_fill()`.
#' @param feature_table `build_feature_table()` result.
#' @param out_dir Group's output directory.
#' @param sample_names Same vector given to `build_feature_table()`.
save_group_outputs <- function(xdata, feature_table, out_dir, sample_names) {
  peaks_dir <- file.path(out_dir, "peaks")
  dir.create(peaks_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(xdata, file.path(peaks_dir, "xdata.rds"))
  write.csv(feature_table, file.path(out_dir, "feature_table.csv"), row.names = FALSE)

  write.csv(
    cbind(feature = feature_table$feature, attr(feature_table, "detected")),
    file.path(out_dir, "feature_table_detected.csv"),
    row.names = FALSE
  )

  message(sprintf("Saved %d features to: %s", nrow(feature_table), out_dir))
}
