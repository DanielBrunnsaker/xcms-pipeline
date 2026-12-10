# The pipeline: IPO-optimized peak picking, failed-injection check,
# retention-time alignment, correspondence and gap filling, giving one
# feature table per column x polarity group. See README.md for details and
# outputs.
#
# Usage:
#   Rscript scripts/run_peak_picking.R <folder> [ipo_scope] [ipo_subset_size]
#     [ipo_fresh] [retgroup_qc_type] [center_sample] [injection_check]
#
#   <folder>            folder with metadata/sample_sheet.xlsx
#   ipo_scope           global (default): one centWave search per group;
#                       batch: one per batch
#   ipo_subset_size     files (or batches) IPO2 searches on, default 4
#   ipo_fresh           true: ignore all caches/checkpoints; default false
#   retgroup_qc_type    QC type for tuning peak grouping: auto (default, ltQC
#                       then sQC), sQC or ltQC
#   center_sample       qc (default): non-flagged QC nearest the median
#                       injection order; middle: xcms's positional default
#   injection_check     what to do with failed injections (R/injection_check.R):
#                       exclude (default), flag (keep them), or stop (write
#                       the check and stop before alignment)

source("R/sample_sheet.R")
source("R/spectrum_mode.R")
source("R/instrument_params.R")
source("R/parallel.R")
source("R/peak_picking.R")
source("R/retgroup_optimization.R")
source("R/injection_check.R")
source("R/sample_qc.R")
source("R/run_info.R")

# --- Arguments ---------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop(
    paste(
      "Usage: Rscript scripts/run_peak_picking.R <folder> [ipo_scope: global|batch]",
      "[ipo_subset_size] [ipo_fresh: true|false] [retgroup_qc_type: auto|sQC|ltQC]",
      "[center_sample: qc|middle] [injection_check: exclude|flag|stop]"
    ),
    call. = FALSE
  )
}
folder <- args[1]
ipo_scope <- if (length(args) >= 2) args[2] else "global"
ipo_subset_size <- if (length(args) >= 3) as.integer(args[3]) else 4
ipo_fresh <- if (length(args) >= 4) as.logical(args[4]) else FALSE
retgroup_qc_type <- if (length(args) >= 5) args[5] else "auto"
center_sample_mode <- if (length(args) >= 6) tolower(args[6]) else "qc"
injection_check_mode <- if (length(args) >= 7) tolower(args[7]) else "exclude"

if (!ipo_scope %in% c("global", "batch")) {
  stop('ipo_scope must be "global" or "batch"', call. = FALSE)
}
if (is.na(ipo_subset_size) || ipo_subset_size < 1) {
  stop("ipo_subset_size must be a positive integer", call. = FALSE)
}
if (is.na(ipo_fresh)) {
  stop('ipo_fresh must be "true" or "false"', call. = FALSE)
}
if (!tolower(retgroup_qc_type) %in% c("auto", "sqc", "ltqc")) {
  stop('retgroup_qc_type must be "auto", "sQC", or "ltQC"', call. = FALSE)
}
if (!center_sample_mode %in% c("qc", "middle")) {
  stop('center_sample must be "qc" or "middle"', call. = FALSE)
}
if (!injection_check_mode %in% c("exclude", "flag", "stop")) {
  stop('injection_check must be "exclude", "flag" or "stop"', call. = FALSE)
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
write_run_info(run_info_path, args, list(
  folder = folder,
  ipo_scope = ipo_scope,
  ipo_subset_size = ipo_subset_size,
  ipo_fresh = ipo_fresh,
  retgroup_qc_type = retgroup_qc_type,
  center_sample = center_sample_mode,
  injection_check = injection_check_mode,
  injection_check_rule = sprintf(
    "fail if peak count < threshold x batch %g quantile of Sample + sQC (min %d reference files); thresholds: %s",
    INJECTION_REFERENCE_QUANTILE, INJECTION_MIN_REFERENCE, format_thresholds(INJECTION_THRESHOLDS)
  ),
  obiwarp = "fixed settings (R/instrument_params.R `alignment$obiwarp`, else xcms defaults), not tuned",
  obiwarp_rtimeDifferenceThreshold = OBIWARP_GAP_THRESHOLD,
  alignment_shift_flag = sprintf("max shift > %g x batch 75th percentile (flag only)", ALIGNMENT_SHIFT_FACTOR),
  alignment_max_failed = sprintf("stop if obiwarp fails for > %g%% of a group's files", 100 * ALIGNMENT_MAX_FAILED_FRACTION),
  peak_density_tuning = sprintf("IPO::optimizeRetGroup(retcorMethod = 'none') on aligned QCs (bw, binSize; minfrac 0.8 for scoring; starting bw %g-%gx median QC peak width, mzwid %g-%g Da)", RETGROUP_BW_FACTORS[1], RETGROUP_BW_FACTORS[2], RETGROUP_MZWID[1], RETGROUP_MZWID[2]),
  correspondence_minFraction = CORRESPONDENCE_MIN_FRACTION,
  blanks_in_correspondence = "NA group: cannot make a feature qualify, still gap-filled",
  workers_default = default_worker_count(),
  workers_alignment = min(4, default_worker_count()),
  workers_gap_filling = min(8, default_worker_count())
))
message(sprintf("Run provenance written to: %s", run_info_path))

included <- get_included(sample_sheet)
if (any(!included)) {
  message(sprintf("Excluding %d file(s) marked include=FALSE.", sum(!included)))
}
sample_sheet <- sample_sheet[included, , drop = FALSE]

# --- Steps for one column x polarity group -----------------------------------

#' IPO2-tune centWave and pick peaks (cached), per group or per batch.
#' @return list(xdata, sheet), with sheet rows in xdata's file order.
pick_group <- function(group_name, group_sheet, out_dir) {
  if (ipo_scope == "global") {
    message(sprintf("\n=== Processing group: %s (%d files) ===", group_name, nrow(group_sheet)))
    centwave_param <- run_ipo_optimization(group_sheet, out_dir, ipo_subset_size, fresh = ipo_fresh)
    xdata <- pick_peaks_cached(
      group_sheet$filepath, centwave_param, get_spectrum_modes(group_sheet),
      cache_path = file.path(out_dir, "picked_peaks.rds"), fresh = ipo_fresh
    )
    return(list(xdata = xdata, sheet = group_sheet))
  }

  batch_sheets <- split(group_sheet, group_sheet$batch)
  picked <- list()
  params <- list()
  for (batch_name in names(batch_sheets)) {
    batch_sheet <- batch_sheets[[batch_name]]
    message(sprintf("\n=== Processing group: %s, batch: %s (%d files) ===", group_name, batch_name, nrow(batch_sheet)))
    batch_out_dir <- file.path(out_dir, batch_name)
    centwave_param <- run_ipo_optimization(batch_sheet, batch_out_dir, ipo_subset_size, fresh = ipo_fresh)
    picked[[batch_name]] <- pick_peaks_cached(
      batch_sheet$filepath, centwave_param, get_spectrum_modes(batch_sheet),
      cache_path = file.path(batch_out_dir, "picked_peaks.rds"), fresh = ipo_fresh
    )
    params[[batch_name]] <- cbind(batch = batch_name, centwave_param_to_row(centwave_param))
  }
  write.csv(do.call(rbind, params), file.path(out_dir, "batch_centwave_params.csv"), row.names = FALSE)

  # Plain c(): xcms adds a method to the generic but exports no `c`, so
  # xcms::c fails.
  list(xdata = do.call(c, picked), sheet = do.call(rbind, batch_sheets))
}

#' Run every step for one group and write its outputs.
process_group <- function(group_name, group_sheet) {
  out_dir <- file.path(output_root, group_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # Copies keep each group folder traceable on its own.
  file.copy(c(sheet_snapshot_path, run_info_path), out_dir)

  message(sprintf("\n=== QC batch coverage for group: %s ===", group_name))
  report_qc_batch_coverage(group_sheet)

  picked <- pick_group(group_name, group_sheet, out_dir)
  xdata <- picked$xdata
  sheet <- picked$sheet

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

  if (injection_check_mode == "stop") {
    message("  injection_check = stop: stopping this group before alignment. Rerun with exclude/flag to continue (peak picking is cached).")
    return(invisible(NULL))
  }

  failed_idx <- which(injection$status == "failed")
  # A failed injection is never the alignment reference or a tuning QC,
  # even when kept (flag mode).
  sheet$qc_flagged <- qc_flags(sheet[["qc_flagged"]], nrow(sheet)) | injection$status == "failed"
  if (length(failed_idx) > 0 && injection_check_mode == "exclude") {
    keep_idx <- setdiff(seq_len(nrow(sheet)), failed_idx)
    if (length(keep_idx) < 2) {
      stop("Fewer than 2 files survive the failed-injection check -- nothing to align.", call. = FALSE)
    }
    xdata <- xcms::filterFile(xdata, file = keep_idx)
    sheet <- sheet[keep_idx, , drop = FALSE]
    message(sprintf("  Excluded %d failed injection(s). QC coverage after exclusion:", length(failed_idx)))
    report_qc_batch_coverage(sheet)
  } else if (length(failed_idx) > 0) {
    message("  injection_check = flag: failed injections reported but kept.")
  }

  instrument_config <- get_instrument_params(group_instrument(sheet), sheet$column[1], sheet$polarity[1])

  message(sprintf("\n--- Aligning retention times for group: %s ---", group_name))
  # Fixed obiwarp settings, not tuned (see R/retgroup_optimization.R). At
  # most 4 workers: each holds a copy of the whole group.
  aligned <- align_group(
    xdata, sheet$sample_type, build_obiwarp_param(instrument_config$alignment),
    injection_order = sheet$injection_order, qc_flagged = sheet$qc_flagged,
    center_sample_mode = center_sample_mode, n_workers = 4,
    out_dir = out_dir, batches = sheet$batch
  )
  xdata <- aligned$xdata
  # Files that failed alignment were dropped; keep the sheet in sync.
  sheet <- sheet[aligned$kept_idx, , drop = FALSE]

  message(sprintf("\n--- Optimizing peak-density grouping params for group: %s ---", group_name))
  density_bounds <- run_density_optimization(
    xdata, out_dir, sheet$sample_type,
    batches = sheet$batch, injection_order = sheet$injection_order,
    qc_flagged = sheet$qc_flagged,
    qc_type = if (tolower(retgroup_qc_type) == "auto") NULL else retgroup_qc_type,
    fresh = ipo_fresh,
    fallback = instrument_config$alignment$density
  )

  message(sprintf("\n--- Grouping peaks and filling gaps for group: %s ---", group_name))
  # At most 8 workers, for the same reason.
  xdata <- correspond_and_fill(xdata, sheet$sample_type, density_bounds, n_workers = 8)

  feature_table <- build_feature_table(xdata, sheet$sample_label, sheet$sample_type)
  save_peak_picking_outputs(xdata, feature_table, out_dir, sheet$sample_label)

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

if (injection_check_mode == "stop") {
  message("\nInjection check done for all groups (injection_check = stop). Review sample_qc.csv, then rerun with exclude or flag.")
} else {
  message("\nAll groups processed.")
}
