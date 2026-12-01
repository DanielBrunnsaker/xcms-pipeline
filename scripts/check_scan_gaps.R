# Diagnostic: scan-time gaps, which make obiwarp fail ("start_idx:end_idx:
# argument of length 0") or align only part of a file. obiwarp keeps only
# the part of a file before its first gap (> 5x the median scan interval).
# Checks the QCs that failed obiwarp in check_qc_quality.R, plus a few that
# passed, with and without the empty scans that read_raw_data() removes.
# Reads scan headers only, so it's fast.
#
# Usage:
#   Rscript scripts/check_scan_gaps.R <folder>
#
# Writes metadata/scan_gap_check.txt (and prints the same).

source("R/sample_sheet.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/check_scan_gaps.R <folder>", call. = FALSE)
}
folder <- args[1]

sheet <- read_sample_sheet(file.path(folder, "metadata", "sample_sheet.xlsx"))
if (!"qc_flag_reason" %in% names(sheet)) {
  stop("The sheet has no qc_flag_reason column -- run check_qc_quality.R first.", call. = FALSE)
}
failed <- which(grepl("obiwarp", sheet$qc_flag_reason))
passed <- head(which(sheet$sample_type == "sQC" & sheet$qc_flagged %in% FALSE), 3)

#' "2-30,500-505" from scan indices.
index_runs <- function(i) {
  if (length(i) == 0) return("none")
  runs <- split(i, cumsum(c(1, diff(i) != 1)))
  text <- paste(vapply(runs, function(r) {
    if (length(r) > 1) paste0(r[1], "-", r[length(r)]) else as.character(r)
  }, character(1)), collapse = ",")
  if (nchar(text) > 200) paste0(substr(text, 1, 200), "...") else text
}

#' Gaps obiwarp would cut at, as "249s->252s", or "none".
scan_gaps <- function(rt) {
  d <- diff(rt)
  g <- which(d > 5 * stats::median(d))
  if (length(g) == 0) "none" else paste(sprintf("%.1fs->%.1fs", rt[g], rt[g + 1]), collapse = ", ")
}

#' Header summary of one file: list(lines, verdict).
check_file <- function(path) {
  h <- mzR::header(mzR::openMSfile(path))
  levels <- table(h$msLevel)
  h <- h[h$msLevel == 1, ]
  empty <- h$peaksCount == 0
  gaps_raw <- scan_gaps(h$retentionTime)
  gaps_filtered <- scan_gaps(h$retentionTime[!empty])
  verdict <- if (gaps_raw != "none") {
    "gaps in the raw file"
  } else if (gaps_filtered != "none") {
    "gaps only after removing empty scans"
  } else {
    "no gaps"
  }
  list(verdict = verdict, lines = c(
    sprintf(
      "  %s; rt %.1f-%.1f s; median scan interval %.3f s",
      paste(sprintf("MS%s: %d scans", names(levels), as.integer(levels)), collapse = ", "),
      min(h$retentionTime), max(h$retentionTime), stats::median(diff(h$retentionTime))
    ),
    sprintf("  empty scans (MS1 index): %s", index_runs(which(empty))),
    sprintf("  gaps, raw file:            %s", gaps_raw),
    sprintf("  gaps, empty scans removed: %s", gaps_filtered)
  ))
}

lines <- sprintf(
  "%d QC(s) failed obiwarp in check_qc_quality.R; checking them plus %d sQC that passed.",
  length(failed), length(passed)
)
verdicts <- character(0)
for (i in c(failed, passed)) {
  status <- if (i %in% failed) "FAILED" else "ok"
  result <- tryCatch(check_file(sheet$filepath[i]), error = function(e) {
    list(verdict = "could not read", lines = paste("  could not read:", conditionMessage(e)))
  })
  if (status == "FAILED") verdicts <- c(verdicts, result$verdict)
  file_lines <- c("", sprintf("%s [%s]  %s", sheet$sample_label[i], status, basename(sheet$filepath[i])), result$lines)
  message(paste(file_lines, collapse = "\n"))
  lines <- c(lines, file_lines)
}

if (length(verdicts) > 0) {
  counts <- table(verdicts)
  summary_lines <- c("", "Failed QCs:", sprintf("  %s: %d", names(counts), as.integer(counts)))
  message(paste(summary_lines, collapse = "\n"))
  lines <- c(lines, summary_lines)
}

out_path <- file.path(folder, "metadata", "scan_gap_check.txt")
writeLines(lines, out_path)
message(sprintf("\nWritten to: %s", out_path))
