# Diagnostic: find completely empty spectra in cached picked_peaks.rds
# files. A trailing empty spectrum crashes obiwarp alignment with "subscript
# out of bounds" (xcms issue #366). read_raw_data() now filters empty
# spectra, so this only matters for caches picked before that.
#
# Usage:
#   Rscript scripts/check_empty_spectra.R <path>
#
# <path>: one picked_peaks.rds (per-spectrum detail), or a directory (one
# summary line per cache found under it, plus which need re-picking).
#
# Examples:
#   Rscript scripts/check_empty_spectra.R /data/output/RP_NEG/B18W40/picked_peaks.rds
#   Rscript scripts/check_empty_spectra.R /data/output/RP_NEG

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/check_empty_spectra.R <picked_peaks.rds path or a directory containing them>", call. = FALSE)
}
target <- args[1]

source("R/parallel.R")
library(xcms)

#' Check one picked_peaks.rds for completely empty spectra.
#' @return data.frame, one row per empty spectrum found (0 rows if none):
#'   file, spectrum_ordinal, total_spectra_in_file, is_trailing, rt.
check_cache <- function(cache_path) {
  cache <- readRDS(cache_path)
  xdata <- cache$xdata
  filepaths <- cache$filepaths
  n_files <- length(filepaths)

  n_peaks_per_spectrum <- MSnbase::peaksCount(xdata)
  file_idx <- xcms::fromFile(xdata)
  rt <- xcms::rtime(xdata)

  empty_idx <- which(n_peaks_per_spectrum == 0)
  if (length(empty_idx) == 0) {
    return(data.frame(
      file = character(0), spectrum_ordinal = integer(0), total_spectra_in_file = integer(0),
      is_trailing = logical(0), rt = numeric(0), stringsAsFactors = FALSE
    ))
  }

  empty_files <- file_idx[empty_idx]
  total_spectra_per_file <- tabulate(file_idx, nbins = n_files)

  # Position within its own file: the crash trigger is a trailing one.
  ordinal_in_file <- vapply(seq_along(empty_idx), function(k) {
    f <- empty_files[k]
    match(empty_idx[k], which(file_idx == f))
  }, integer(1))

  data.frame(
    file = basename(filepaths[empty_files]),
    spectrum_ordinal = ordinal_in_file,
    total_spectra_in_file = total_spectra_per_file[empty_files],
    is_trailing = ordinal_in_file >= total_spectra_per_file[empty_files] - 2, # last 3 scans
    rt = rt[empty_idx],
    stringsAsFactors = FALSE
  )
}

if (dir.exists(target)) {
  cache_paths <- list.files(target, pattern = "^picked_peaks\\.rds$", recursive = TRUE, full.names = TRUE)
  if (length(cache_paths) == 0) {
    stop(sprintf("No picked_peaks.rds found anywhere under: %s", target), call. = FALSE)
  }
  message(sprintf(
    "Found %d picked_peaks.rds file(s) under %s -- checking each in parallel (%d workers)...",
    length(cache_paths), target, default_worker_count()
  ))

  # Each check re-reads raw files from disk, so run them in parallel.
  check_one <- function(cache_path) {
    label <- basename(dirname(cache_path)) # batch scope: <batch>; global scope: <group>
    detail <- tryCatch(check_cache(cache_path), error = function(e) conditionMessage(e))
    list(cache_path = cache_path, label = label, detail = detail)
  }
  results <- BiocParallel::bplapply(cache_paths, check_one, BPPARAM = bp_workers())

  flagged <- character(0)
  for (res in results) {
    if (is.character(res$detail)) {
      message(sprintf("  %s: FAILED to check (%s)", res$label, res$detail))
      next
    }
    detail <- res$detail
    if (nrow(detail) == 0) {
      message(sprintf("  %s: clean (no empty spectra)", res$label))
    } else {
      n_files_affected <- length(unique(detail$file))
      n_trailing <- sum(detail$is_trailing)
      message(sprintf(
        "  %s: %d empty spectrum/spectra across %d file(s) (%d trailing) -- %s",
        res$label, nrow(detail), n_files_affected, n_trailing, paste(unique(detail$file), collapse = ", ")
      ))
      flagged <- c(flagged, res$cache_path)
    }
  }

  cat("\n=== Summary ===\n")
  if (length(flagged) == 0) {
    cat("No picked_peaks.rds needs invalidating -- no empty spectra found anywhere.\n")
  } else {
    cat(sprintf("%d of %d picked_peaks.rds file(s) need to be deleted and re-picked:\n", length(flagged), length(cache_paths)))
    cat(paste(" ", flagged, collapse = "\n"), "\n")
  }
} else if (file.exists(target)) {
  detail <- check_cache(target)
  if (nrow(detail) == 0) {
    cat("No completely empty spectra found -- this bug's specific trigger isn't present in this file set.\n")
  } else {
    cat(sprintf(
      "\n%d empty spectrum/spectra found, across %d file(s):\n\n",
      nrow(detail), length(unique(detail$file))
    ))
    print(detail[order(-detail$is_trailing, detail$file), ])

    cat(sprintf(
      "\n%d of these are trailing (within the last 3 scans of their file) -- the pattern known to trigger the crash.\n",
      sum(detail$is_trailing)
    ))

    cat("\n=== Per-file summary ===\n")
    per_file <- aggregate(spectrum_ordinal ~ file, data = detail, FUN = length)
    names(per_file)[2] <- "n_empty_spectra"
    print(per_file[order(-per_file$n_empty_spectra), ])
  }
} else {
  stop(sprintf("Path not found: %s", target), call. = FALSE)
}
