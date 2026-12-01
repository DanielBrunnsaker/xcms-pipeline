# Flags faulty QC injections before run_peak_picking.R, so IPO never tunes
# on a bad QC. Rules are in check_qc_quality() (R/qc_quality.R).
#
# Usage:
#   Rscript scripts/check_qc_quality.R <folder> [include_ltqc]
#
#   include_ltqc   true (default) checks sQC and ltQC; false checks sQC only
#
# Writes `qc_flagged`, `qc_peak_ratio` and `qc_flag_reason` into the sheet,
# and metadata/qc_quality_report.html.

source("R/sample_sheet.R")
source("R/spectrum_mode.R")
source("R/instrument_params.R")
source("R/parallel.R")
source("R/peak_picking.R") # robust_adjust_rtime(), select_center_sample()
source("R/injection_check.R")
source("R/qc_quality.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/check_qc_quality.R <folder> [include_ltqc: true|false]", call. = FALSE)
}
folder <- args[1]
include_ltqc <- if (length(args) >= 2) as.logical(args[2]) else TRUE
if (is.na(include_ltqc)) {
  stop('include_ltqc must be "true" or "false"', call. = FALSE)
}

sheet_path <- file.path(folder, "metadata", "sample_sheet.xlsx")
if (!file.exists(sheet_path)) {
  stop(sprintf(
    "Sample sheet not found: %s\n(Run generate_sample_sheet.R first, or place a reviewed sheet there by hand.)",
    sheet_path
  ), call. = FALSE)
}

sample_sheet <- read_sample_sheet(sheet_path)
validate_sample_sheet(sample_sheet)

# Drop columns from the old median-based rule so stale values don't linger.
sample_sheet$qc_flagged_global <- NULL
sample_sheet$qc_flagged_batch <- NULL
sample_sheet$qc_flagged <- FALSE
sample_sheet$qc_peak_ratio <- NA_real_
sample_sheet$qc_flag_reason <- NA_character_

# Skip include=FALSE rows, but keep them in sample_sheet: it's written back
# in full.
included <- get_included(sample_sheet)
if (any(!included)) {
  message(sprintf("Excluding %d file(s) marked include=FALSE from QC checks.", sum(!included)))
}
checkable_sheet <- sample_sheet[included, , drop = FALSE]

message(sprintf("Including ltQC in checks: %s\n", include_ltqc))

groups <- split(checkable_sheet, paste(checkable_sheet$column, checkable_sheet$polarity, sep = "_"))
results_by_group <- list()

for (group_name in names(groups)) {
  group_sheet <- groups[[group_name]]
  qc_types <- if (include_ltqc) c("sQC", "ltQC") else "sQC"
  qc_sheet <- group_sheet[group_sheet$sample_type %in% qc_types, , drop = FALSE]

  if (nrow(qc_sheet) < 2) {
    message(sprintf(
      "\n=== Group: %s: fewer than 2 QC files, nothing to compare, skipping ===",
      group_name
    ))
    next
  }

  # Study samples as the peak-count reference, so a batch where every QC
  # failed is still caught.
  reference_sheet <- select_reference_samples(group_sheet, n_per_batch = 10)

  message(sprintf(
    "\n=== Checking QC quality for group: %s (%d QC files, %d reference samples) ===",
    group_name, nrow(qc_sheet), nrow(reference_sheet)
  ))
  result <- check_qc_quality(qc_sheet, reference_sheet)
  results_by_group[[group_name]] <- result

  match_idx <- match(result$filepath, sample_sheet$filepath)
  sample_sheet$qc_flagged[match_idx] <- result$flagged
  sample_sheet$qc_peak_ratio[match_idx] <- result$peak_ratio
  sample_sheet$qc_flag_reason[match_idx] <- result$reason

  print(result[, c(
    "sample_label", "raw_peak_count", "peak_ratio", "aligned_feature_count", "flagged", "reason"
  )])

  injection <- attr(result, "injection_check")
  report_injection_check(injection[injection$filepath %in% result$filepath, , drop = FALSE], group_name)

  n_flagged <- sum(result$flagged)
  if (n_flagged > 0) {
    message(sprintf("Flagged %d of %d QC file(s) as likely faulty.", n_flagged, nrow(qc_sheet)))
  } else {
    message("No QC files flagged.")
  }
}

if (length(results_by_group) > 0) {
  report_path <- file.path(folder, "metadata", "qc_quality_report.html")
  generate_qc_report(results_by_group, report_path)
}

backup_file(sheet_path)
writexl::write_xlsx(sample_sheet, sheet_path)
message(sprintf("\nUpdated sample sheet written to: %s", sheet_path))
