# Screen xcms's peakGroups alignment, and no alignment, against the saved
# obiwarp alignment, for a method where scripts/check_alignment.R found
# obiwarp mis-aligning part of the run (and scripts/try_obiwarp.R found no
# obiwarp setting that fixes it). Uses step 3's saved peaks only, no raw
# files; reads only, changes nothing.
#
# peakGroups is xcms's original alignment (Smith et al. 2006): per file, a
# smooth curve (loess) through the RT deviations of compounds found in
# nearly all of the fitted files, so it can't bend one stretch of a file the
# way obiwarp can. Here the anchor compounds are split in two, alternating
# by RT: peakGroups is fitted on one half and every alignment is scored on
# the other half, on all ltQC files. Two ways of fitting:
# - on the sQCs: the ltQCs are then adjusted from the sQCs before and after
#   them in injection order, as samples would be (xcms's subset alignment);
# - on the ltQCs themselves.
# Each at span 0.1, 0.2 (xcms's default) and 0.3 (IPO's range).
#
# Usage:
#   Rscript scripts/try_peakgroups.R <folder>
#
# Writes metadata/peakgroups_trials.txt (report) and
# metadata/peakgroups_trials.csv (one row per alignment).

suppressPackageStartupMessages(library(xcms))
source("R/sample_sheet.R")
source("R/alignment_check.R")
source("R/alignment_trials.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/try_peakgroups.R <folder>", call. = FALSE)
}
folder <- args[1]
options(width = 250)

sheet <- read_sample_sheet(file.path(folder, "metadata", "sample_sheet.xlsx"))
sheet$qc_flagged <- qc_flags(sheet[["qc_flagged"]], nrow(sheet))
groups <- unique(paste(sheet$column, sheet$polarity, sep = "_")[get_included(sheet)])

as_table <- function(df) utils::capture.output(print(df, row.names = FALSE))
lines <- character(0)
all_scores <- list()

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

  file_names <- basename(xcms::fileNames(xdata))
  files <- sheet[match(file_names, basename(sheet$filepath)), , drop = FALSE]
  message("Finding anchor compounds...")
  setup <- alignment_screen_setup(xdata, files)
  if (!is.null(setup$skip)) {
    lines <- c(lines, setup$skip)
    next
  }
  qc_idx <- setup$qc$idx
  n_qc <- length(qc_idx)
  halves <- split_anchors(setup$anchor_rt)
  score <- halves$score
  r_score <- setup$rt_raw[score, , drop = FALSE]
  score_row <- function(setting, rt_new, fit_on = NA_character_, span = NA_real_, fit_anchors = NA_integer_,
                        failed = 0L, note = "") {
    data.frame(
      setting = setting, fit_on = fit_on, span = span, fit_anchors = fit_anchors,
      score_alignment(r_score, rt_new, setup$in_window[score], setup$problem[score], setup$tol),
      files_failed = failed, note = note
    )
  }
  scores <- list(
    score_row("no alignment", r_score),
    score_row("current (saved run)", setup$rt_aligned[score, , drop = FALSE], fit_on = "obiwarp")
  )

  # The fits: on the ltQCs themselves, and (if the QC files are ltQCs) on
  # the sQCs, with the ltQCs adjusted from them.
  fits <- list()
  sqc_idx <- which(files$sample_type == "sQC" & !files$qc_flagged)
  sqc_idx <- sqc_idx[order(files$injection_order[sqc_idx])]
  sqc_note <- ""
  if (setup$qc$type == "ltQC" && length(sqc_idx) >= 2) {
    message(sprintf("Looking up the anchors in %d sQC files...", length(sqc_idx)))
    in_sqc <- anchor_rts_in(xdata, setup, sqc_idx)
    all_idx <- c(sqc_idx, qc_idx)
    all_idx <- all_idx[order(files$injection_order[all_idx])]
    fits$sQC <- list(
      scans = setup$scans_raw[all_idx], pgm = peak_group_matrix(in_sqc$rt_raw, halves$fit, in_sqc$ambiguous),
      subset = match(sqc_idx, all_idx), scored = match(qc_idx, all_idx)
    )
    sqc_note <- sprintf("%d sQC files", length(sqc_idx))
  } else {
    sqc_note <- "fit on sQCs skipped (QC files aren't ltQCs, or fewer than 2 sQCs)"
  }
  fits$ltQC <- list(
    scans = setup$scans_raw[qc_idx], pgm = peak_group_matrix(setup$rt_raw, halves$fit),
    subset = integer(0), scored = seq_len(n_qc)
  )
  rm(xdata)
  gc()

  for (fit_on in names(fits)) {
    f <- fits[[fit_on]]
    for (span in PEAKGROUPS_SPANS) {
      setting <- sprintf("pg-%s-%g", fit_on, span)
      message(sprintf("%s: peakGroups fitted on %d %s anchors, span %g...", setting, nrow(f$pgm), fit_on, span))
      result <- tryCatch(peakgroups_realign(f$scans, f$pgm, f$subset, f$scored, r_score, span), error = function(e) e)
      if (inherits(result, "error")) {
        message(sprintf("  Failed: %s", conditionMessage(result)))
        scores[[length(scores) + 1]] <- score_row(
          setting, matrix(NA_real_, nrow(r_score), ncol(r_score)), fit_on, span, nrow(f$pgm),
          failed = n_qc, note = conditionMessage(result)
        )
        next
      }
      scores[[length(scores) + 1]] <- score_row(
        setting, result$rt_new, fit_on, span, nrow(f$pgm),
        note = paste(result$warnings, collapse = "; ")
      )
    }
  }
  scores <- do.call(rbind, scores)

  window_text <- if (nrow(setup$window) == 0) {
    "No problem window (alignment didn't spread more than 5% of the anchors in any RT region further)."
  } else {
    sprintf(
      "Problem window: %s s; of the scored anchors, %d in it and %d problem anchors (those the saved alignment spread further).",
      paste(sprintf("%g-%g", setup$window$rt_from, setup$window$rt_to), collapse = ", "),
      sum(setup$in_window[score]), sum(setup$problem[score])
    )
  }
  lines <- c(
    lines,
    sprintf(
      "%d %s files; %d anchor compounds, %d to fit peakGroups on and %d to score every alignment on. Median peak width %.1f s; tolerance %.1f s. sQCs: %s.",
      n_qc, setup$qc$type, length(score), sum(halves$fit), sum(score), setup$peak_width, setup$tol, sqc_note
    ),
    window_text, "",
    as_table(scores), "",
    peakgroups_verdict(scores, setup$peak_width, n_qc)
  )
  all_scores[[group_name]] <- cbind(group = group_name, scores)
}

lines <- c(
  sprintf("peakGroups trials: %s (%s)", folder, format(Sys.time(), "%Y-%m-%d %H:%M")),
  lines, "",
  "How to read this:",
  "- Every row is scored on the same anchor compounds in all ltQC files: the half peakGroups wasn't",
  "  fitted on. 'no alignment' is the raw RTs; 'current (saved run)' is step 3's obiwarp.",
  "- pg-sQC-<span>: peakGroups fitted on the sQCs; the ltQCs aren't in the fit and are adjusted from",
  "  the sQCs before and after them in injection order, the way samples would be. The real test.",
  "  pg-ltQC-<span>: fitted on the ltQCs themselves (other compounds than those scored).",
  "  fit_anchors: compounds fitted on (found in at least 90% of the fitted files). span: share of",
  "  them each point of the loess curve uses; larger is smoother.",
  "- spread_*: a compound's RT spread over the ltQCs (central 90%), median and 90th percentile over",
  "  the compounds. worse_pct: compounds spread more than half a peak width further than without",
  "  alignment; window_worse_pct: the same in the problem window. problem_spread_s: the compounds",
  "  obiwarp spread further. files_bent: files bent in the problem window (see try_obiwarp.R).",
  "- note: xcms's warnings. 'overcorrection warning': a fitted curve goes over 2x beyond the",
  "  deviations it was fitted to. 'RT order repaired': xcms had to keep adjusted times increasing.",
  "- Passing: no failures, typical spread within a peak width and no larger than with no alignment,",
  "  worse_pct and window_worse_pct at most 5, bent files at most 2% of the files."
)

out_dir <- file.path(folder, "metadata")
writeLines(lines, file.path(out_dir, "peakgroups_trials.txt"))
if (length(all_scores) > 0) utils::write.csv(do.call(rbind, all_scores), file.path(out_dir, "peakgroups_trials.csv"), row.names = FALSE)
message(paste(lines, collapse = "\n"))
message(sprintf("\nWritten to: %s", file.path(out_dir, "peakgroups_trials.txt")))
