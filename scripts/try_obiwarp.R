# Screen obiwarp settings for a method whose alignment check
# (scripts/check_alignment.R) found obiwarp mis-aligning part of the run.
# Reads step 3's saved output and the raw files; changes nothing.
#
# 1. The problem window (RT regions where alignment spread more than 5% of
#    the anchor compounds further) and which QC files obiwarp bends there,
#    by plate, QC name and batch.
# 2. Re-aligns a sample of QC files against the run's reference, one file
#    at a time as step 3 does, with the obiwarp settings IPO tunes
#    (gapInit, gapExtend, binSize) at the corners of IPO's own ranges, and
#    with xcms's defaults against two other reference files. Each setting is
#    scored on the anchors; nothing is re-picked.
#
# Usage:
#   Rscript scripts/try_obiwarp.R <folder> [n_files]
#     n_files: QC files re-aligned per setting (default 20).
#
# Writes metadata/obiwarp_trials.txt (report), metadata/obiwarp_trials.csv
# (one row per setting) and metadata/obiwarp_trial_files.csv (per QC file,
# its bend in the problem window).

suppressPackageStartupMessages(library(xcms))
source("R/sample_sheet.R")
source("R/parallel.R")
source("R/peak_picking.R")
source("R/alignment_check.R")
source("R/obiwarp_trials.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/try_obiwarp.R <folder> [n_files]", call. = FALSE)
}
folder <- args[1]
n_trial_files <- if (length(args) >= 2) as.integer(args[2]) else TRIAL_FILES
options(width = 250)

sheet <- read_sample_sheet(file.path(folder, "metadata", "sample_sheet.xlsx"))
sheet$qc_flagged <- qc_flags(sheet[["qc_flagged"]], nrow(sheet))
groups <- unique(paste(sheet$column, sheet$polarity, sep = "_")[get_included(sheet)])

as_table <- function(df) utils::capture.output(print(df, row.names = FALSE))
lines <- character(0)
all_scores <- list()
all_bends <- list()

for (group_name in groups) {
  group_dir <- file.path(folder, "output", group_name)
  xdata_path <- file.path(group_dir, "peaks", "xdata.rds")
  lines <- c(lines, "", sprintf("=== %s ===", group_name))
  if (!file.exists(xdata_path)) {
    lines <- c(lines, "No peaks/xdata.rds yet (run step 3 first); skipped.")
    next
  }
  message(sprintf("\n=== %s: loading %s ===", group_name, xdata_path))
  xdata <- readRDS(xdata_path)
  if (!xcms::hasAdjustedRtime(xdata) || !xcms::hasFeatures(xdata)) {
    lines <- c(lines, "The saved data has no aligned retention times or no features; skipped.")
    next
  }

  # --- QC files, peaks and anchors (as in check_alignment.R) -------------
  file_names <- basename(xcms::fileNames(xdata))
  files <- sheet[match(file_names, basename(sheet$filepath)), , drop = FALSE]
  qc <- choose_qc_files(files)
  qc_idx <- qc$idx
  n_qc <- length(qc_idx)
  if (n_qc < 3) {
    lines <- c(lines, sprintf("Fewer than 3 usable QC files (%s); skipped.", qc$type))
    next
  }
  cp <- xcms::chromPeaks(xdata)
  detected <- !xcms::chromPeakData(xdata)$is_filled
  fd <- xcms::featureDefinitions(xdata)
  peak_feature <- rep(NA_integer_, nrow(cp))
  peak_feature[unlist(fd$peakidx)] <- rep(seq_len(nrow(fd)), lengths(fd$peakidx))
  qc_pos <- match(cp[, "sample"], qc_idx)
  in_qc <- detected & !is.na(qc_pos)
  peak_width <- stats::median(cp[in_qc, "rtmax"] - cp[in_qc, "rtmin"])
  tol <- ALIGN_TOL_PEAK_WIDTHS * peak_width
  in_qc_feature <- in_qc & !is.na(peak_feature)
  detected_files <- lapply(
    split(qc_pos[in_qc_feature], factor(peak_feature[in_qc_feature], levels = seq_len(nrow(fd)))),
    unique
  )
  qc_peaks <- data.frame(file = qc_pos[in_qc], mz = cp[in_qc, "mz"], rt = cp[in_qc, "rt"], into = cp[in_qc, "into"])
  message("Finding anchor compounds...")
  anchor_set <- qc_anchor_rts(
    fd, detected_files, qc_peaks, qc_idx,
    xcms::rtime(xdata, adjusted = TRUE, bySample = TRUE), xcms::rtime(xdata, adjusted = FALSE, bySample = TRUE)
  )
  rm(cp, qc_peaks, detected_files)
  n_anchors <- length(anchor_set$anchors)
  if (n_anchors < MIN_ANCHORS) {
    lines <- c(lines, sprintf("Fewer than %d anchors: too few to judge alignment; skipped.", MIN_ANCHORS))
    next
  }
  rt_raw <- anchor_set$rt_raw
  rt_aligned <- anchor_set$rt_aligned

  # --- 1. The problem window and the files bent in it ---------------------
  spread <- anchor_rt_spread(rt_raw, rt_aligned)
  anchor_rt <- apply(rt_aligned, 1, stats::median, na.rm = TRUE)
  window <- problem_regions(spread_by_rt_region(anchor_rt, spread, tol))
  in_window <- in_regions(anchor_rt, window)
  problem <- problem_anchors(spread, in_window, tol)
  lines <- c(lines, sprintf(
    "%d %s files, %d anchor compounds, median peak width %.1f s. Tolerance: %.1f s (half a peak width).",
    n_qc, qc$type, n_anchors, peak_width, tol
  ))

  bend <- rep(NA_real_, n_qc)
  if (nrow(window) == 0) {
    lines <- c(lines, "No problem window: alignment didn't spread more than 5% of the anchors in any RT region further. Trials are scored on the whole run.")
  } else {
    bend <- window_bend(rt_raw, rt_aligned, problem, !in_window)
    lines <- c(
      lines,
      sprintf(
        "Problem window: %s s (RT regions where alignment spread more than 5%% of the anchors more than %.1f s further), %d anchors. Problem anchors (those alignment spread further): %d, spread %.1f s before alignment, %.1f s after.",
        paste(sprintf("%g-%g", window$rt_from, window$rt_to), collapse = ", "), tol, sum(in_window), sum(problem),
        stats::median(spread$raw_s[problem], na.rm = TRUE), stats::median(spread$aligned_s[problem], na.rm = TRUE)
      ),
      "", "-- 1. Which QC files obiwarp bends in the window --",
      "Bend: how much further alignment shifts a file's problem anchors than its anchors outside the window."
    )
    breaks <- seq(floor(min(bend, na.rm = TRUE)), ceiling(max(bend, na.rm = TRUE)) + 1, by = 1)
    counts <- table(cut(bend, breaks, right = FALSE))
    lines <- c(lines, "Files by bend (s):", as_table(data.frame(bend_s = names(counts), files = as.integer(counts))))
    by_value <- function(column, label) {
      if (!column %in% names(files) || all(is.na(files[[column]][qc_idx]))) {
        return(character(0))
      }
      value <- factor(files[[column]][qc_idx], levels = unique(files[[column]][qc_idx]))
      tab <- tapply(bend, value, function(b) sprintf("%.1f (%d)", stats::median(b, na.rm = TRUE), length(b)))
      sprintf("Median bend (s) by %s, (files): %s", label, paste(names(tab), tab, sep = " ", collapse = ", "))
    }
    lines <- c(lines, by_value("plate", "plate"), by_value("sample_name", "QC name"), by_value("batch", "batch"))
    all_bends[[group_name]] <- data.frame(
      group = group_name, files[qc_idx, intersect(c("sample_label", "batch", "plate", "sample_name", "injection_order"), names(files))],
      window_bend_s = round(bend, 2)
    )
  }

  # --- 2. Obiwarp settings on a sample of QC files ------------------------
  log_path <- file.path(group_dir, "alignment_log.csv")
  reference <- NA_integer_
  if (file.exists(log_path)) {
    align_log <- utils::read.csv(log_path, stringsAsFactors = FALSE)
    if ("status" %in% names(align_log)) reference <- match(align_log$file[align_log$status == "reference"][1], file_names)
  }
  if (is.na(reference)) {
    message("No reference in alignment_log.csv; picking it as step 3 does (center_sample = qc).")
    reference <- center_sample_index(files$sample_type, files$injection_order, files$qc_flagged)
  }
  alt_references <- pick_alt_references(files$sample_type, files$injection_order, files$qc_flagged, reference)
  trial_cols <- pick_trial_files(bend, n_trial_files, exclude = which(qc_idx %in% c(reference, alt_references)))
  trial_idx <- qc_idx[trial_cols]
  settings <- obiwarp_trial_settings(reference, alt_references)
  settings$reference_file <- files$sample_label[settings$reference]

  # The trial subsets: each reference plus the trial files, without the
  # saved alignment. Built now so the full data can be freed.
  message(sprintf("Subsetting %d trial files and %d reference file(s)...", length(trial_idx), length(unique(settings$reference))))
  subsets <- lapply(unique(settings$reference), function(ref) {
    sub_files <- sort(c(ref, trial_idx))
    list(files = sub_files, xdata = xcms::filterFile(xdata, file = sub_files, keepAdjustedRtime = FALSE))
  })
  names(subsets) <- unique(settings$reference)
  rm(xdata)
  gc()

  r <- rt_raw[, trial_cols, drop = FALSE]
  score_row <- function(setting, rt_new, failed = 0L, minutes = NA_real_) {
    cbind(setting = setting, score_alignment(r, rt_new, in_window, problem, tol), files_failed = failed, minutes = round(minutes, 1))
  }
  scores <- list(
    score_row("no alignment", r),
    score_row("current (saved run)", rt_aligned[, trial_cols, drop = FALSE])
  )
  for (k in seq_len(nrow(settings))) {
    s <- settings[k, ]
    sub <- subsets[[as.character(s$reference)]]
    message(sprintf(
      "\nSetting %d of %d: %s (gapInit %g, gapExtend %g, binSize %g; reference %s)",
      k, nrow(settings), s$setting, s$gapInit, s$gapExtend, s$binSize, s$reference_file
    ))
    param <- xcms::ObiwarpParam(
      binSize = s$binSize, gapInit = s$gapInit, gapExtend = s$gapExtend,
      centerSample = match(s$reference, sub$files)
    )
    started <- Sys.time()
    result <- tryCatch(robust_adjust_rtime(sub$xdata, param, n_workers = min(4, default_worker_count())), error = function(e) e)
    minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
    if (inherits(result, "error")) {
      message(sprintf("  Failed: %s", conditionMessage(result)))
      scores[[length(scores) + 1]] <- score_row(s$setting, matrix(NA_real_, nrow(r), ncol(r)), length(trial_idx), minutes)
      next
    }
    pos <- match(trial_idx, sub$files)
    kept <- match(pos, result$kept_idx)
    adjusted <- xcms::rtime(result$xdata, adjusted = TRUE, bySample = TRUE)
    rt_new <- realign_matrix(
      r, xcms::rtime(sub$xdata, adjusted = FALSE, bySample = TRUE)[pos],
      lapply(kept, function(i) if (is.na(i)) NULL else adjusted[[i]])
    )
    scores[[length(scores) + 1]] <- score_row(s$setting, rt_new, sum(is.na(kept)), minutes)
    message(sprintf("  Done in %.1f min.", minutes))
  }
  rm(subsets)
  gc()

  scores <- do.call(rbind, scores)
  scores <- merge(scores, settings[, c("setting", "gapInit", "gapExtend", "binSize", "reference_file")], by = "setting", all.x = TRUE, sort = FALSE)
  scores <- scores[match(c("no alignment", "current (saved run)", settings$setting), scores$setting), ]
  scores <- scores[, c(
    "setting", "gapInit", "gapExtend", "binSize", "reference_file", "spread_median_s", "spread_q90_s", "worse_pct",
    "window_worse_pct", "problem_spread_s", "files_bent", "files_failed", "minutes"
  )]
  lines <- c(
    lines, "",
    sprintf(
      "-- 2. obiwarp settings on %d of the %s files (spread evenly over the range of bends), against the run's reference (%s) unless noted --",
      length(trial_idx), qc$type, files$sample_label[reference]
    ),
    as_table(scores), "",
    obiwarp_trial_verdict(scores, peak_width)
  )
  all_scores[[group_name]] <- cbind(group = group_name, scores)
}

lines <- c(
  sprintf("obiwarp trials: %s (%s)", folder, format(Sys.time(), "%Y-%m-%d %H:%M")),
  lines, "",
  "How to read this:",
  "- Anchors: as in check_alignment.R (compounds detected in most QC files, no similar compound nearby).",
  "- Bend: if RTs agree before alignment, a correct alignment shifts a file about equally everywhere.",
  "  Measured on the problem anchors, so a bend in part of the window isn't diluted by the rest.",
  "  Two clusters of bends (e.g. around 0 and around 3 s) mean obiwarp takes one of two paths through",
  "  the window depending on the file. The median bend by plate / QC name / batch shows whether that",
  "  follows something about the files.",
  "- Settings: 'default' is xcms's defaults, which step 3 used (its scores should match 'current').",
  "  'ipo-N': the corners of IPO's own obiwarp ranges (gapInit 0-0.4, gapExtend 2.1-2.7, binSize",
  "  0.7-1: IPO's profStep). gapInit/gapExtend: penalties for leaving the straight path; higher",
  "  bends less. binSize: m/z bin width (Da) of the profiles obiwarp compares. 'ref-N': xcms's",
  "  defaults against another reference file (reference_file).",
  "- spread_*: a compound's RT spread over the trial files (central 90%), median and 90th percentile",
  "  over the anchors. worse_pct: anchors alignment spread more than half a peak width further than",
  "  before alignment; window_worse_pct: the same within the problem window. problem_spread_s: the",
  "  median spread of the problem anchors (those the saved alignment spread further). files_bent:",
  "  trial files whose bend is more than half a peak width from the typical trial file's. Over a",
  "  sample of files, so compare rows, not with check_alignment.R's numbers.",
  "- A setting passes with: no failures, typical spread within a peak width and no larger than with",
  "  no alignment, worse_pct and window_worse_pct at most 5, no bent files. A setting chosen here",
  "  is confirmed by rerunning step 3 and check_alignment.R on all files."
)

out_dir <- file.path(folder, "metadata")
writeLines(lines, file.path(out_dir, "obiwarp_trials.txt"))
if (length(all_scores) > 0) utils::write.csv(do.call(rbind, all_scores), file.path(out_dir, "obiwarp_trials.csv"), row.names = FALSE)
if (length(all_bends) > 0) utils::write.csv(do.call(rbind, all_bends), file.path(out_dir, "obiwarp_trial_files.csv"), row.names = FALSE)
message(paste(lines, collapse = "\n"))
message(sprintf("\nWritten to: %s", file.path(out_dir, "obiwarp_trials.txt")))
