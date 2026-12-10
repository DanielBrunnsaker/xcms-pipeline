# Alignment and grouping check per method, from step 3's saved output
# (output/<column>_<polarity>/peaks/xdata.rds). Reads only; reruns nothing.
#
# - Alignment: on the QC files (ltQC, else sQC), does obiwarp bring the
#   same compound to the same retention time across the study? Ends with a
#   verdict on whether obiwarp's default settings need tuning.
# - Grouping: do the tuned peak-density `bw` and `binSize` fit: features
#   holding two peaks from one file, and compounds split into two features.
#
# Usage:
#   Rscript scripts/check_alignment.R <folder>
#
# Writes metadata/alignment_check.txt (report), plus
# metadata/alignment_check_files.csv (per QC file),
# metadata/alignment_check_batches.csv and
# metadata/alignment_check_split_pairs.csv.

suppressPackageStartupMessages(library(xcms))
source("R/sample_sheet.R")
source("R/alignment_check.R")
source("R/retgroup_optimization.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/check_alignment.R <folder>", call. = FALSE)
}
folder <- args[1]
options(width = 250)

sheet <- read_sample_sheet(file.path(folder, "metadata", "sample_sheet.xlsx"))
sheet$qc_flagged <- qc_flags(sheet[["qc_flagged"]], nrow(sheet))
groups <- unique(paste(sheet$column, sheet$polarity, sep = "_")[get_included(sheet)])

as_table <- function(df) utils::capture.output(print(df, row.names = FALSE))
min_qc_files <- 10

lines <- character(0)
all_files <- list()
all_batches <- list()
all_splits <- list()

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

  # --- Files and the QC set ---------------------------------------------
  file_names <- basename(xcms::fileNames(xdata))
  files <- sheet[match(file_names, basename(sheet$filepath)), , drop = FALSE]
  if (anyNA(files$sample_type)) {
    lines <- c(lines, sprintf(
      "WARNING: %d file(s) in the saved data aren't in the sample sheet; left out.", sum(is.na(files$sample_type))
    ))
  }
  usable <- function(type) which(files$sample_type %in% type & !files$qc_flagged)
  n_usable <- c(ltQC = length(usable("ltQC")), sQC = length(usable("sQC")))
  qc_type <- if (n_usable[["ltQC"]] >= min_qc_files) {
    "ltQC"
  } else if (n_usable[["sQC"]] >= min_qc_files) {
    "sQC"
  } else {
    names(which.max(n_usable))
  }
  qc_idx <- usable(qc_type)
  qc_idx <- qc_idx[order(files$injection_order[qc_idx])]
  n_qc <- length(qc_idx)
  if (n_qc < 3) {
    lines <- c(lines, sprintf("Fewer than 3 usable QC files (%s); skipped.", qc_type))
    next
  }

  # --- Peaks and features -----------------------------------------------
  message("Extracting peaks and features...")
  cp <- xcms::chromPeaks(xdata)
  detected <- !xcms::chromPeakData(xdata)$is_filled
  fd <- xcms::featureDefinitions(xdata)
  n_features <- nrow(fd)
  peak_feature <- rep(NA_integer_, nrow(cp))
  peak_feature[unlist(fd$peakidx)] <- rep(seq_len(n_features), lengths(fd$peakidx))

  qc_pos <- match(cp[, "sample"], qc_idx)
  in_qc <- detected & !is.na(qc_pos)
  peak_width <- stats::median(cp[in_qc, "rtmax"] - cp[in_qc, "rtmin"])
  tol <- ALIGN_TOL_PEAK_WIDTHS * peak_width
  in_qc_feature <- in_qc & !is.na(peak_feature)
  detected_files <- lapply(
    split(qc_pos[in_qc_feature], factor(peak_feature[in_qc_feature], levels = seq_len(n_features))),
    unique
  )

  grouping <- xcms::processHistory(xdata, type = "Peak grouping")
  density <- if (length(grouping) > 0) xcms::processParam(grouping[[length(grouping)]]) else NULL
  bw <- if (is.null(density)) NA_real_ else density@bw
  bin_size <- if (is.null(density)) NA_real_ else density@binSize
  bin_ppm <- if (!is.null(density) && methods::.hasSlot(density, "ppm")) density@ppm else 0

  lines <- c(
    lines,
    sprintf(
      "Files in the aligned data: %d. Alignment check on %d non-flagged %s files%s.",
      length(file_names), n_qc, qc_type,
      if (qc_type == "ltQC") "" else sprintf(" (only %d usable ltQC files)", n_usable[["ltQC"]])
    ),
    sprintf("Median peak width (%s): %.1f s.", qc_type, peak_width),
    sprintf(
      "Grouping in use: bw %.2f s, binSize %.4f Da%s = %s ppm at m/z 100, 300, 600.",
      bw, bin_size, if (bin_ppm > 0) sprintf(" + %g ppm", bin_ppm) else "",
      paste(bin_width_ppm(bin_size, bin_ppm, c(100, 300, 600)), collapse = ", ")
    )
  )

  rt_adjusted_list <- xcms::rtime(xdata, adjusted = TRUE, bySample = TRUE)
  rt_raw_list <- xcms::rtime(xdata, adjusted = FALSE, bySample = TRUE)

  # --- Alignment --------------------------------------------------------
  message("Checking alignment on anchor compounds...")
  candidates <- select_anchors(fd$mzmed, fd$rtmed, lengths(detected_files), n_qc)
  qc_peaks <- data.frame(
    file = qc_pos[in_qc], mz = cp[in_qc, "mz"], rt = cp[in_qc, "rt"], into = cp[in_qc, "into"]
  )
  hits <- match_anchor_peaks(fd$mzmed[candidates], fd$rtmed[candidates], qc_peaks, n_qc)
  clear <- ambiguous_share(hits) <= ANCHOR_MAX_AMBIGUOUS
  anchors <- candidates[clear]
  hits <- hits[clear, , drop = FALSE]
  lines <- c(
    lines, "", "-- Alignment (obiwarp, fixed settings) --",
    sprintf(
      "Anchor compounds: %d (features detected in >= %.0f%% of the %s files, no other common feature within %g ppm and %g s; %d more dropped as ambiguous: 2+ peaks in the window in > %.0f%% of files).",
      length(anchors), 100 * ANCHOR_MIN_DETECT, qc_type, ANCHOR_PPM, 2 * ANCHOR_RT_WINDOW_S,
      sum(!clear), 100 * ANCHOR_MAX_AMBIGUOUS
    )
  )
  if (length(anchors) < MIN_ANCHORS) {
    lines <- c(lines, sprintf("Fewer than %d anchors: too few to judge alignment; skipped.", MIN_ANCHORS))
  } else {
    rt_aligned <- matrix(qc_peaks$rt[hits], nrow(hits))
    found <- which(!is.na(hits))
    rt_raw <- matrix(NA_real_, nrow(hits), ncol(hits))
    rt_raw[found] <- unadjust_rt(
      qc_peaks$rt[hits[found]], qc_idx[qc_peaks$file[hits[found]]], rt_adjusted_list, rt_raw_list
    )

    spread <- anchor_rt_spread(rt_raw, rt_aligned)
    wide_hits <- match_anchor_peaks(fd$mzmed[anchors], fd$rtmed[anchors], qc_peaks, n_qc, WIDE_PPM, WIDE_RT_WINDOW_S)
    qc_files <- cbind(
      files[qc_idx, c("sample_label", "batch", "injection_order")],
      file_rt_deviation(rt_raw, rt_aligned),
      file_wide_offset(wide_hits, qc_peaks, fd$mzmed[anchors], fd$rtmed[anchors])
    )
    # Judged only where at least half the anchors were found.
    judged <- qc_files$anchors_found >= 0.5 * length(anchors)
    qc_files$worse <- judged & qc_files$aligned_dev_s > qc_files$raw_dev_s + tol
    log_path <- file.path(group_dir, "alignment_log.csv")
    if (file.exists(log_path)) {
      align_log <- utils::read.csv(log_path, stringsAsFactors = FALSE)
      qc_files$max_shift_s <- align_log$max_shift_s[match(file_names[qc_idx], align_log$file)]
    }
    batches <- summarise_alignment_by_batch(qc_files, length(anchors), tol)
    q90 <- function(x) stats::quantile(x, 0.9, na.rm = TRUE, names = FALSE)
    regions <- spread_by_rt_region(apply(rt_aligned, 1, stats::median, na.rm = TRUE), spread, tol)

    judged_files <- qc_files[judged, , drop = FALSE]
    worst <- judged_files[order(-judged_files$aligned_dev_s), , drop = FALSE][seq_len(min(10, nrow(judged_files))), , drop = FALSE]
    num_cols <- vapply(qc_files, is.numeric, logical(1)) & names(qc_files) != "injection_order"
    qc_files[num_cols] <- lapply(qc_files[num_cols], round, 2)
    worst[num_cols] <- lapply(worst[num_cols], round, 2)
    batch_num <- vapply(batches, is.double, logical(1))
    batches[batch_num] <- lapply(batches[batch_num], round, 2)

    lines <- c(
      lines,
      sprintf(
        "RT spread of a compound over the %s files (central 90%%): median %.1f s before alignment -> %.1f s after; 90%% of compounds: %.1f s -> %.1f s.",
        qc_type, stats::median(spread$raw_s, na.rm = TRUE), stats::median(spread$aligned_s, na.rm = TRUE),
        q90(spread$raw_s), q90(spread$aligned_s)
      ),
      sprintf(
        "QC files that alignment moved more than %.1f s (half a peak width) further from the rest: %d of %d.",
        tol, sum(qc_files$worse, na.rm = TRUE), n_qc
      ),
      "", "Per batch, in injection order:", as_table(batches),
      "", sprintf("%s files furthest off after alignment (top %d, of files with at least half the anchors found):", qc_type, nrow(worst)), as_table(worst),
      "", sprintf(
        "By RT region (%g s): anchors' median spread before and after alignment, and the share alignment spread more than %.1f s further:",
        RT_REGION_S, tol
      ),
      as_table(regions),
      "", alignment_verdict(spread, qc_files, batches, peak_width)
    )
    all_files[[group_name]] <- cbind(group = group_name, qc_files)
    all_batches[[group_name]] <- cbind(group = group_name, batches)
  }

  # --- Grouping ---------------------------------------------------------
  message("Checking grouping...")
  mz_width <- 1e6 * (fd$mzmax - fd$mzmin) / fd$mzmed
  q <- function(x, p) round(stats::quantile(x, p, na.rm = TRUE, names = FALSE), 1)
  assigned <- detected & !is.na(peak_feature)
  merged <- merged_peak_summary(
    peak_feature[assigned], cp[assigned, "sample"], cp[assigned, "mz"], cp[assigned, "rt"], cp[assigned, "into"],
    n_features, peak_width
  )
  splits <- find_split_pairs(fd$mzmed, fd$rtmed, detected_files, n_qc)
  common <- sum(lengths(detected_files) >= 0.5 * n_qc)
  qc_batch <- files$batch[qc_idx]
  batch_levels <- unique(qc_batch)
  splits$batches_a <- vapply(splits$feature_a, function(f) describe_batches(detected_files[[f]], qc_batch, batch_levels), "")
  splits$batches_b <- vapply(splits$feature_b, function(f) describe_batches(detected_files[[f]], qc_batch, batch_levels), "")
  split_cause <- ""
  if (nrow(splits) > 0) {
    in_split <- in_qc_feature & peak_feature %in% c(splits$feature_a, splits$feature_b)
    gaps <- split_pair_rt_gaps(
      splits$feature_a, splits$feature_b, peak_feature[in_split], cp[in_split, "rt"],
      unadjust_rt(cp[in_split, "rt"], cp[in_split, "sample"], rt_adjusted_list, rt_raw_list)
    )
    splits <- cbind(splits, gaps)
    split_cause <- sprintf(
      " Of these, %d were apart already before alignment (drift alignment didn't remove) and %d were split by alignment (together before it).",
      sum(gaps$cause == "before alignment", na.rm = TRUE), sum(gaps$cause == "alignment", na.rm = TRUE)
    )
  }
  feature_ids <- rownames(fd)
  if (is.null(feature_ids)) feature_ids <- sprintf("FT%05d", seq_len(n_features))
  splits$feature_a <- feature_ids[splits$feature_a]
  splits$feature_b <- feature_ids[splits$feature_b]

  lines <- c(
    lines, "", "-- Grouping (peak density) --",
    sprintf("Features: %d. Feature m/z width (ppm): median %.1f, 90%% %.1f, 99%% %.1f.",
            n_features, q(mz_width, 0.5), q(mz_width, 0.9), q(mz_width, 0.99)),
    sprintf(
      "Merged peaks: %.1f%% of features have a file with 2+ detected peaks (%.2f%% of feature x file cells). Of those cells: %.0f%% RT apart (> a peak width; median gap %.1f s), %.0f%% m/z apart (> %g ppm), %.0f%% one peak picked twice.",
      merged$features_pct, merged$cells_pct, merged$rt_apart_pct, merged$median_rt_gap_s,
      merged$mz_apart_pct, ANCHOR_PPM, merged$picked_twice_pct
    ),
    sprintf(
      "Likely split compounds: %d pair(s) (same m/z within %g ppm, RT within %g s, detected in different %s files). For scale: %d features are detected in at least half the %s files.%s",
      nrow(splits), ANCHOR_PPM, ANCHOR_RT_WINDOW_S, qc_type, common, qc_type, split_cause
    )
  )
  if (nrow(splits) > 0) {
    lines <- c(lines, as_table(utils::head(splits, 15)))
    all_splits[[group_name]] <- cbind(group = group_name, splits)
  }
  if (!is.na(bw) && !is.na(bin_size)) {
    message("Regrouping the QC peaks at other bw values...")
    trial_peaks <- cbind(mz = cp[in_qc, "mz"], rt = cp[in_qc, "rt"], sample = qc_pos[in_qc], into = cp[in_qc, "into"])
    bws <- sort(unique(c(signif(BW_TRIAL_FACTORS * peak_width, 2), bw)))
    trials <- bw_trials(trial_peaks, n_qc, bws, bin_size, bin_ppm, peak_width)
    trials$in_use <- ifelse(trials$bw == bw, "<-", "")
    lines <- c(
      lines, "",
      sprintf(
        "Other bw values, regrouping only the %s peaks (m/z bin in use; minFraction 0.2): split compounds vs files with two compounds merged in one feature:",
        qc_type
      ),
      as_table(trials)
    )
  }

  history_path <- file.path(group_dir, "density_history.rds")
  if (file.exists(history_path)) {
    rounds <- retgroup_history_table(readRDS(history_path))
    num <- vapply(rounds, is.double, logical(1))
    rounds[num] <- lapply(rounds[num], signif, 4)
    lines <- c(
      lines, "",
      "IPO's grouping search, per round (it stops at the first round that doesn't raise both GS and RCS, and returns the round before: 'returned'):",
      as_table(rounds)
    )
  }
  rm(xdata, cp)
  gc()
}

lines <- c(
  sprintf("Alignment and grouping check: %s (%s)", folder, format(Sys.time(), "%Y-%m-%d %H:%M")),
  lines, "",
  "How to read this:",
  "- Anchors: compounds detected in most QC files (ltQC: the same material in every batch) with no",
  "  similar compound nearby. In each QC file the anchor's peak is looked up directly (within 5 ppm",
  "  and 30 s of aligned RT), so a batch the grouping split off is still measured.",
  "- RT spread: width of the central 90% of one compound's RTs over the QC files. Before alignment",
  "  it's the drift; after, it's what grouping has to bridge. Aim: under a peak width.",
  "- raw_offset_s, aligned_offset_s: a batch's typical shift from the study median, before and after",
  "  alignment. 'still offset' (over half a peak width after): obiwarp under-corrects that batch.",
  "- files_worse / worse: QC files alignment moved over half a peak width further from the rest:",
  "  over-warping. max_shift_s is from alignment_log.csv.",
  "  Anchors with 2+ peaks in the window in many files are dropped: two compounds there, or two the",
  "  grouping merged into one feature, would make the RT jump between them.",
  "- anchors_found_pct below 50: few anchors seen in that batch, so it isn't judged. The wide lookup",
  "  (30 ppm, 60 s) says why: anchors_found_wide_pct high with mz_offset_ppm far from 0 means the",
  "  batch's m/z is off (mass calibration, 'm/z off'); with wide_aligned_offset_s large, its RT is",
  "  more than 30 s off; low in both, the compounds aren't there (low signal, or different material).",
  "- VERDICT: tuning is needed if, after alignment, compounds still spread over more than a peak",
  "  width, the spread grew, any batch is still offset, or more than 2% of QC files got worse.",
  "- bw: the RT bandwidth of peak-density grouping. One compound's peaks spread over more than about",
  "  2 x bw can split into two features; two compounds at the same m/z closer than that merge.",
  "  binSize (+ ppm): the m/z bin width.",
  "- Merged peaks: a file with 2+ peaks in one feature; the feature table keeps only the one nearest",
  "  the feature's median RT. RT apart: bw too wide (or isomers). m/z apart: binSize too wide.",
  "  Picked twice: one peak split by peak picking, not grouping.",
  "- Split compounds: same m/z and nearby RT, but detected in different QC files. If batches_a and",
  "  batches_b are different batch ranges, drift divided the compound: alignment under-corrects or",
  "  bw is too narrow for what alignment leaves.",
  "- By RT region: worse_pct well above 0 in a region means obiwarp warps that part of the run
  wrongly in some files, which per-batch and per-file medians hide.
- Split pairs: rt_gap_raw_s vs rt_gap_aligned_s. 'before alignment': the halves were apart in raw
  RT too (a real shift alignment can't remove, e.g. a compound-specific change; a larger bw
  rejoins them). 'alignment': together before alignment, apart after (obiwarp mis-warped them).
- Other bw values: the same ltQC peaks regrouped at each bw. split_pairs falls as bw grows,
  merged_rt_apart_cells_pct rises (two compounds within about 2 x bw at the same m/z merging).
  The bw in use is marked '<-'. These counts come from the ltQCs alone, so they're comparable
  between rows, not with the full table's numbers above.
- IPO rounds: GS = good groups^2 / bad groups, where a good group has exactly one peak in every",
  "  tuning file; RCS rises as groups get tighter in RT. A returned round at the edge of its range",
  "  means the search stopped there, not that it found an optimum."
)

out_dir <- file.path(folder, "metadata")
writeLines(lines, file.path(out_dir, "alignment_check.txt"))
write_if_any <- function(x, name) {
  if (length(x) > 0) utils::write.csv(do.call(rbind, x), file.path(out_dir, name), row.names = FALSE)
}
write_if_any(all_files, "alignment_check_files.csv")
write_if_any(all_batches, "alignment_check_batches.csv")
write_if_any(all_splits, "alignment_check_split_pairs.csv")
message(paste(lines, collapse = "\n"))
message(sprintf("\nWritten to: %s", file.path(out_dir, "alignment_check.txt")))
