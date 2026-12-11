# The pipeline: IPO-optimized peak picking, failed-injection check,
# retention-time alignment, correspondence and gap filling, giving one
# feature table per column x polarity group. See README.md for details and
# outputs.
#
# Usage:
#   Rscript scripts/run_peak_picking.R <folder> [key=value ...]
#
#   <folder>          folder with metadata/sample_sheet.xlsx
#   alignment         peakgroups (default) or obiwarp (R/alignment.R)
#   ipo_subset_size   QC files IPO2 tunes centWave on, default 8
#   fresh             true: ignore all caches and checkpoints; default false
#   injection_check   what to do with failed injections (R/injection_check.R):
#                     flag (default: keep them, marked in sample_qc.csv, without
#                     letting them shape tuning, alignment or features),
#                     exclude (drop them), or stop (write the check and stop
#                     before alignment)
#
# e.g. Rscript scripts/run_peak_picking.R /data alignment=obiwarp

source("R/sample_sheet.R")
source("R/spectrum_mode.R")
source("R/instrument_params.R")
source("R/parallel.R")
source("R/peak_picking.R")
source("R/injection_check.R")
source("R/alignment.R")
source("R/retgroup_optimization.R")
source("R/correspondence.R")
source("R/sample_qc.R")
source("R/run_info.R")

# --- Arguments ---------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/run_peak_picking.R <folder> [alignment=peakgroups|obiwarp] [ipo_subset_size=8] [fresh=false] [injection_check=flag|exclude|stop]", call. = FALSE)
}
folder <- args[1]
opts <- parse_named_args(
  args[-1],
  defaults = list(alignment = "peakgroups", ipo_subset_size = 8L, fresh = FALSE, injection_check = "flag"),
  choices = list(alignment = c("peakgroups", "obiwarp"), injection_check = c("flag", "exclude", "stop"))
)
if (opts$ipo_subset_size < 1) {
  stop("ipo_subset_size must be a positive integer", call. = FALSE)
}

sheet_path <- file.path(folder, "metadata", "sample_sheet.xlsx")
output_root <- file.path(folder, "output")
if (!file.exists(sheet_path)) {
  stop(sprintf(
    "Sample sheet not found: %s\n(Run generate_sample_sheet.R first, or place a reviewed sheet there by hand.)",
    sheet_path
  ), call. = FALSE)
}

# --- Run log, sheet snapshot and provenance ----------------------------------
# All share one timestamp. The log captures everything printed to the console
# (messages, warnings and errors included), so warnings from a long run
# aren't lost.

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
run_stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

log_path <- file.path(output_root, sprintf("log_%s.txt", run_stamp))
log_con <- file(log_path, open = "wt")
sink(log_con, split = TRUE)
log_line <- function(text) {
  cat(text, file = log_con)
  flush(log_con)
}
globalCallingHandlers(
  message = function(m) log_line(conditionMessage(m)),
  warning = function(w) log_line(sprintf("Warning: %s\n", conditionMessage(w))),
  error = function(e) log_line(sprintf("Error: %s\n", conditionMessage(e)))
)
message(sprintf("Logging this run to: %s", log_path))

sample_sheet <- read_sample_sheet(sheet_path)
validate_sample_sheet(sample_sheet)

# The sheet exactly as used, so output stays traceable after the live sheet
# is edited.
sheet_snapshot_path <- file.path(output_root, sprintf("sample_sheet_snapshot_%s.xlsx", run_stamp))
file.copy(sheet_path, sheet_snapshot_path)
message(sprintf("Sample sheet snapshot for this run: %s", sheet_snapshot_path))

run_info_path <- file.path(output_root, sprintf("run_info_%s.txt", run_stamp))
write_run_info(run_info_path, args, c(list(folder = folder), opts, list(
  injection_check_rule = sprintf(
    "fail if peak count < threshold x batch %g quantile of Sample + sQC (min %d reference files); thresholds: %s",
    INJECTION_REFERENCE_QUANTILE, INJECTION_MIN_REFERENCE, format_thresholds(INJECTION_THRESHOLDS)
  ),
  alignment_settings = if (opts$alignment == "obiwarp") {
    sprintf(
      "xcms's default obiwarp settings, not tuned; rtimeDifferenceThreshold %g; stop if obiwarp fails for > %g%% of a group's files",
      OBIWARP_GAP_THRESHOLD, 100 * ALIGNMENT_MAX_FAILED_FRACTION
    )
  } else {
    paste("per file on every non-blank file, not tuned:", paste(names(PEAKGROUPS_SETTINGS), unlist(PEAKGROUPS_SETTINGS), sep = " = ", collapse = ", "))
  },
  alignment_shift_flag = sprintf("max shift > %g x batch 75th percentile (flag only)", ALIGNMENT_SHIFT_FACTOR),
  peak_density_tuning = sprintf("IPO::optimizeRetGroup(retcorMethod = 'none') on aligned QCs (bw, binSize; minfrac 0.8 for scoring; starting bw %g-%gx median QC peak width, mzwid %g-%g Da)", RETGROUP_BW_FACTORS[1], RETGROUP_BW_FACTORS[2], RETGROUP_MZWID[1], RETGROUP_MZWID[2]),
  correspondence_minFraction = CORRESPONDENCE_MIN_FRACTION,
  blanks_and_failed_injections = "not used for tuning or to fit alignment (adjusted from the files around them); NA group in correspondence: cannot make a feature qualify, still gap-filled",
  workers_default = default_worker_count(),
  workers_obiwarp = min(4, default_worker_count()),
  workers_gap_filling = min(8, default_worker_count())
)))
message(sprintf("Run provenance written to: %s", run_info_path))

included <- get_included(sample_sheet)
if (any(!included)) {
  message(sprintf("Excluding %d file(s) marked include=FALSE.", sum(!included)))
}
sample_sheet <- sample_sheet[included, , drop = FALSE]

# --- Steps for one column x polarity group -----------------------------------

#' Run every step for one group and write its outputs.
process_group <- function(group_name, group_sheet) {
  out_dir <- file.path(output_root, group_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # Copies keep each group folder traceable on its own.
  file.copy(c(sheet_snapshot_path, run_info_path), out_dir)

  message(sprintf("\n=== QC batch coverage for group: %s ===", group_name))
  report_qc_batch_coverage(group_sheet)

  message(sprintf("\n=== Processing group: %s (%d files) ===", group_name, nrow(group_sheet)))
  centwave_param <- run_ipo_optimization(group_sheet, out_dir, opts$ipo_subset_size, fresh = opts$fresh)
  xdata <- pick_peaks_cached(
    group_sheet$filepath, centwave_param, get_spectrum_modes(group_sheet),
    cache_path = file.path(out_dir, "picked_peaks.rds"), fresh = opts$fresh
  )
  sheet <- group_sheet

  # Before alignment tuning, alignment, grouping and gap filling, all of
  # which a missed injection would distort.
  message(sprintf("\n--- Checking for failed injections in group: %s ---", group_name))
  injection <- check_injections(sheet, peak_counts_per_file(xdata))
  injection$median_peak_width_s <- round(median_peak_widths(xcms::chromPeaks(xdata), nrow(sheet)), 2)
  report_injection_check(injection, group_name)
  write_injection_check(injection, out_dir)
  # Written now so a group that stops later still has its summary; replaced
  # by the full version at the end.
  sample_qc_path <- file.path(out_dir, "sample_qc.csv")
  write.csv(build_sample_qc(injection), sample_qc_path, row.names = FALSE)

  if (opts$injection_check == "stop") {
    message("  injection_check = stop: stopping this group before alignment. Rerun with exclude/flag to continue (peak picking is cached).")
    return(invisible(NULL))
  }

  failed_idx <- which(injection$status == "failed")
  # Kept (flag mode), a failed injection is never a tuning QC or the obiwarp
  # reference, and doesn't shape alignment or features (R/alignment.R,
  # R/correspondence.R).
  sheet$failed_injection <- injection$status == "failed"
  sheet$qc_flagged <- qc_flags(sheet[["qc_flagged"]], nrow(sheet)) | sheet$failed_injection
  if (length(failed_idx) > 0 && opts$injection_check == "exclude") {
    keep_idx <- setdiff(seq_len(nrow(sheet)), failed_idx)
    if (length(keep_idx) < 2) {
      stop("Fewer than 2 files survive the failed-injection check -- nothing to align.", call. = FALSE)
    }
    xdata <- xcms::filterFile(xdata, file = keep_idx)
    sheet <- sheet[keep_idx, , drop = FALSE]
    message(sprintf("  Excluded %d failed injection(s). QC coverage after exclusion:", length(failed_idx)))
    report_qc_batch_coverage(sheet)
  } else if (length(failed_idx) > 0) {
    message(sprintf(
      "  injection_check = flag: %d failed injection(s) kept, marked injection_status = failed in sample_qc.csv. Drop them before any downstream step.",
      length(failed_idx)
    ))
  }

  message(sprintf("\n--- Aligning retention times for group: %s (%s) ---", group_name, opts$alignment))
  aligned <- align_group(xdata, sheet, opts$alignment, out_dir)
  xdata <- aligned$xdata
  # Files that failed alignment were dropped; keep the sheet in sync.
  sheet <- sheet[aligned$kept_idx, , drop = FALSE]

  message(sprintf("\n--- Optimizing peak-density grouping params for group: %s ---", group_name))
  density_bounds <- run_density_optimization(
    xdata, out_dir, sheet$sample_type,
    batches = sheet$batch, injection_order = sheet$injection_order,
    qc_flagged = sheet$qc_flagged,
    fresh = opts$fresh,
    fallback = get_instrument_params(group_instrument(sheet), sheet$column[1], sheet$polarity[1])$density
  )

  message(sprintf("\n--- Grouping peaks and filling gaps for group: %s ---", group_name))
  # At most 8 workers, for the same reason.
  xdata <- correspond_and_fill(xdata, sheet$sample_type, density_bounds, failed = sheet$failed_injection, n_workers = 8)

  feature_table <- build_feature_table(xdata, sheet$sample_label, sheet$sample_type)
  save_group_outputs(xdata, feature_table, out_dir, sheet$sample_label)

  sample_qc <- build_sample_qc(injection, aligned$log, feature_table, sheet$filepath)
  write.csv(sample_qc, sample_qc_path, row.names = FALSE)
  message(sprintf("  Per-sample summary written to: %s", sample_qc_path))
}

# --- Run every group ---------------------------------------------------------
# Groups are independent: a failing group is reported at the end (non-zero
# exit) instead of stopping the groups after it.

groups <- split(sample_sheet, paste(sample_sheet$column, sample_sheet$polarity, sep = "_"))
failed_groups <- list()

for (group_name in names(groups)) {
  group_error <- tryCatch({
    process_group(group_name, groups[[group_name]])
    NULL
  }, error = function(e) conditionMessage(e))

  if (!is.null(group_error)) {
    message(sprintf("\n!!! Group %s FAILED: %s\n(continuing with the remaining groups)", group_name, group_error))
    failed_groups[[group_name]] <- group_error
  }
}

if (length(failed_groups) > 0) {
  stop(sprintf(
    "%d of %d group(s) failed:\n%s",
    length(failed_groups), length(groups),
    paste(sprintf("  %s: %s", names(failed_groups), unlist(failed_groups)), collapse = "\n")
  ), call. = FALSE)
}

if (opts$injection_check == "stop") {
  message("\nInjection check done for all groups (injection_check = stop). Review sample_qc.csv, then rerun with exclude or flag.")
} else {
  message("\nAll groups processed.")
}
