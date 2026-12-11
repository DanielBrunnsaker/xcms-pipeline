# Flags failed QC injections (sQC and ltQC) before run_peak_picking.R, so IPO
# never tunes on one. Rule: check_qc_quality() (R/injection_check.R).
#
# Usage:
#   Rscript scripts/check_qc_quality.R <folder>
#
# Writes `qc_flagged`, `qc_peak_ratio` and `qc_flag_reason` into the sheet.

source("R/sample_sheet.R")
source("R/spectrum_mode.R")
source("R/instrument_params.R")
source("R/parallel.R")
source("R/peak_picking.R") # pick_peaks()
source("R/injection_check.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/check_qc_quality.R <folder>", call. = FALSE)
}
sheet_path <- file.path(args[1], "metadata", "sample_sheet.xlsx")
if (!file.exists(sheet_path)) {
  stop(sprintf(
    "Sample sheet not found: %s\n(Run generate_sample_sheet.R first, or place a reviewed sheet there by hand.)",
    sheet_path
  ), call. = FALSE)
}

sample_sheet <- read_sample_sheet(sheet_path)
validate_sample_sheet(sample_sheet)
sample_sheet$qc_flagged <- FALSE
sample_sheet$qc_peak_ratio <- NA_real_
sample_sheet$qc_flag_reason <- NA_character_

# include=FALSE rows are skipped but kept: the sheet is written back in full.
checkable <- sample_sheet[get_included(sample_sheet), , drop = FALSE]
groups <- split(checkable, paste(checkable$column, checkable$polarity, sep = "_"))

for (group_name in names(groups)) {
  group_sheet <- groups[[group_name]]
  qc_sheet <- group_sheet[group_sheet$sample_type %in% c("sQC", "ltQC"), , drop = FALSE]
  if (nrow(qc_sheet) < 2) {
    message(sprintf("\n=== %s: fewer than 2 QC files, skipped ===", group_name))
    next
  }
  # Study samples in the peak-count reference, so a batch where every QC
  # failed is still caught.
  reference_sheet <- select_reference_samples(group_sheet, n_per_batch = 10)
  message(sprintf(
    "\n=== %s: %d QC files, %d reference samples ===", group_name, nrow(qc_sheet), nrow(reference_sheet)
  ))
  result <- check_qc_quality(qc_sheet, reference_sheet)

  m <- match(result$filepath, sample_sheet$filepath)
  sample_sheet$qc_flagged[m] <- result$flagged
  sample_sheet$qc_peak_ratio[m] <- result$peak_ratio
  sample_sheet$qc_flag_reason[m] <- result$reason

  injection <- attr(result, "injection_check")
  report_injection_check(injection[injection$filepath %in% result$filepath, , drop = FALSE], group_name)
  message(sprintf("Flagged %d of %d QC file(s).", sum(result$flagged), nrow(result)))
}

backup_file(sheet_path)
writexl::write_xlsx(sample_sheet, sheet_path)
message(sprintf("\nUpdated sample sheet written to: %s", sheet_path))
