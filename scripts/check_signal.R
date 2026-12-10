# Signal diagnostics per method and batch: the noise floor (to set
# centWave's `noise` and `prefilter` from data), and per-batch signal and
# noise (to see why a batch has few detections). Reads up to 2 ltQCs and 2
# sQCs, the middle blank and the middle flagged QC (if any) of every batch,
# every 20th MS1 scan, centroided the way the pipeline does. If step 3 has
# run, adds the study samples' per-batch medians from
# output/<column>_<polarity>/sample_qc.csv.
#
# Usage:
#   Rscript scripts/check_signal.R <folder> [qc_per_batch] [scan_step]
#
# Writes metadata/signal_check.txt (report), plus
# metadata/signal_check_files.csv and metadata/signal_check_batches.csv.

source("R/sample_sheet.R")
source("R/spectrum_mode.R")
source("R/instrument_params.R")
source("R/parallel.R")
source("R/signal_check.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/check_signal.R <folder> [qc_per_batch] [scan_step]", call. = FALSE)
}
folder <- args[1]
qc_per_batch <- if (length(args) >= 2) as.integer(args[2]) else 2L
scan_step <- if (length(args) >= 3) as.integer(args[3]) else 20L
if (is.na(qc_per_batch) || qc_per_batch < 1 || is.na(scan_step) || scan_step < 1) {
  stop("qc_per_batch and scan_step must be positive integers", call. = FALSE)
}

sheet <- read_sample_sheet(file.path(folder, "metadata", "sample_sheet.xlsx"))
validate_sample_sheet(sheet)
sheet <- sheet[get_included(sheet), , drop = FALSE]

#' One file's centroid summary. Runs on a worker, so it only uses its
#' arguments and MSnbase; `summarise` is summarise_centroids().
file_signal <- function(filepath, spectrum_mode, scan_step, noise, prefilter_int, summarise) {
  tryCatch({
    suppressPackageStartupMessages(library(MSnbase))
    raw <- filterEmptySpectra(filterMsLevel(readMSData(filepath, mode = "onDisk"), 1L))
    raw <- raw[seq(1, length(raw), by = scan_step)]
    # Same centroiding as read_raw_data() (R/spectrum_mode.R).
    if (identical(spectrum_mode, "profile")) raw <- pickPeaks(raw)
    cbind(summarise(intensity(raw), noise, prefilter_int), error = NA_character_)
  }, error = function(e) {
    cbind(summarise(list(), noise, prefilter_int), error = conditionMessage(e))
  })
}

lines <- character(0)
all_files <- list()
all_batches <- list()

for (group_name in names(split(sheet, paste(sheet$column, sheet$polarity, sep = "_")))) {
  group_sheet <- sheet[paste(sheet$column, sheet$polarity, sep = "_") == group_name, , drop = FALSE]
  instrument <- group_instrument(group_sheet)
  config <- get_instrument_params(instrument, group_sheet$column[1], group_sheet$polarity[1])
  cw <- if (is.null(config)) default_ipo2_search_space()$cwParam else build_centwave_param(config$starting_values)
  noise <- cw@noise
  prefilter <- cw@prefilter

  files <- select_signal_files(group_sheet, qc_per_batch)
  modes <- get_spectrum_modes(files)
  message(sprintf(
    "\n=== %s: reading %d file(s) (every %dth MS1 scan) ===",
    group_name, nrow(files), scan_step
  ))
  results <- BiocParallel::bpmapply(
    file_signal, files$filepath, modes,
    MoreArgs = list(
      scan_step = scan_step, noise = noise, prefilter_int = prefilter[2],
      summarise = summarise_centroids
    ),
    SIMPLIFY = FALSE, BPPARAM = bp_workers(workers = 8)
  )
  summary <- cbind(
    group = group_name,
    files[, c("sample_label", "batch", "sample_type", "qc_flagged", "injection_order")],
    spectrum_mode = modes,
    do.call(rbind, results),
    row.names = NULL
  )
  failed <- !is.na(summary$error)
  ok <- summary[!failed, , drop = FALSE]

  qc_path <- file.path(folder, "output", group_name, "sample_qc.csv")
  sample_qc <- if (file.exists(qc_path)) utils::read.csv(qc_path, stringsAsFactors = FALSE) else NULL
  batches <- summarise_signal_by_batch(ok, sample_qc)
  all_files[[group_name]] <- summary
  all_batches[[group_name]] <- cbind(group = group_name, batches)

  lines <- c(
    lines, "",
    sprintf("=== %s (instrument: %s) ===", group_name, instrument),
    sprintf(
      "Read %d file(s): %d QC, %d flagged QC, %d blank; every %dth MS1 scan; %s.",
      nrow(ok), sum(ok$sample_type %in% c("sQC", "ltQC") & !ok$qc_flagged),
      sum(ok$sample_type %in% c("sQC", "ltQC") & ok$qc_flagged), sum(ok$sample_type == "Blank"), scan_step,
      if (any(modes %in% "profile")) "profile files centroided like the pipeline (MSnbase::pickPeaks)" else "centroid files as stored"
    ),
    sprintf(
      "centWave intensity cutoffs in use: noise %g, prefilter %g scans >= %g (%s).",
      noise, prefilter[1], prefilter[2],
      if (is.null(config)) "generic IPO2 defaults" else "R/instrument_params.R"
    )
  )
  if (any(failed)) {
    lines <- c(lines, sprintf(
      "WARNING: %d file(s) couldn't be read: %s",
      sum(failed), paste(sprintf("%s (%s)", summary$sample_label[failed], summary$error[failed]), collapse = "; ")
    ))
  }
  lines <- c(
    lines, "",
    "Centroid intensities by sample type (median over files):",
    format_signal_table(summarise_signal_by_type(ok)),
    "",
    sprintf(
      "Per batch, in injection order%s:",
      if (is.null(sample_qc)) " (run step 3 to add the study samples' columns)" else ""
    ),
    format_signal_table(batches, digits = 2)
  )
}

lines <- c(
  sprintf("Signal check: %s (%s)", folder, format(Sys.time(), "%Y-%m-%d %H:%M")),
  lines, "",
  "How to read this:",
  "- noise_mode: the most common centroid intensity, roughly the noise floor. In blanks it's",
  "  the instrument's noise; set centWave `noise` near it, not far above (peaks lost at",
  "  picking can't come back; extra noise peaks are removed by later filters).",
  "- pct_below_noise: share of centroids centWave ignores at the current `noise`. Judge the",
  "  cutoffs against the Blank and sQC rows: sQCs are pools of the study samples (ltQCs can",
  "  run more concentrated).",
  "- ltqc_signal_rel, sqc_signal_rel: the batch's signal (median summed intensity per scan)",
  "  relative to the study's median of the same QC type. ltQC is the same material in every",
  "  batch, so it's the clean comparison; sQCs are batch pools. Below 0.5 (ltQC, else sQC)",
  "  is noted as 'low signal'.",
  "- flagged_qc_*: one QC flagged in step 2. Low signal with a noise floor like the blank's",
  "  means nothing was injected (empty vial); a noise floor far above the blank's means noise.",
  "- Low signal with a normal noise floor: the instrument was less sensitive (e.g. a dirty",
  "  source). Normal signal but few sample peaks: look at sample_median_peak_width_s",
  "  (chromatography) instead."
)

out_dir <- file.path(folder, "metadata")
writeLines(lines, file.path(out_dir, "signal_check.txt"))
utils::write.csv(do.call(rbind, all_files), file.path(out_dir, "signal_check_files.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, all_batches), file.path(out_dir, "signal_check_batches.csv"), row.names = FALSE)
message(paste(lines, collapse = "\n"))
message(sprintf("\nWritten to: %s", file.path(out_dir, "signal_check.txt")))
