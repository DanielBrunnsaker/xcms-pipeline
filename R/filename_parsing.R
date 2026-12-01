# Parsing of mzML filenames:
#   DATE_BATCH_COLUMN_POLARITY_SAMPLENAME_INJORDER[.raw].mzML
# - Sample name is a sample ID, a QC (sQC/ltQC) or a blank (SolvBlank).
# - "Plate<N>" may be appended to the batch or prepended to the sample name;
#   a literal "Plate_" marker is stripped first.
# - Batch and sample name may carry extra "_" segments (e.g.
#   "B12W24_240610_plates_N29-32"); only the first segment is kept. POS|NEG
#   anchors the match, so the split is still unambiguous.

MZML_FILENAME_PATTERN <- paste0(
  "^(\\d{4}-\\d{2}-\\d{2})_",  # date
  "(.+)_",                    # batch (+ any ignorable extra "_" segments)
  "([^_]+)_",                 # column
  "(POS|NEG)_",                # polarity
  "(.+)_",                     # sample name (+ any ignorable extra "_" segments)
  "(\\d+)",                    # injection order
  "(?:\\.raw)?\\.mzml$"        # ".raw" before the extension is optional
)

#' Keep only the first "_"-delimited segment of a field (drops the extra
#' text described in the header).
first_underscore_segment <- function(field) {
  strsplit(field, "_", fixed = TRUE)[[1]][1]
}

# TODO: assumed to carry no information (e.g. whether an ID after it, like
# "N10", ever matters). Not verified.
SUPERFLUOUS_FILENAME_MARKERS <- c("Plate_")

# Sample-name prefixes (case-insensitive) that mark QCs and blanks.
SAMPLE_TYPE_PREFIXES <- c(
  "sQC" = "sQC",
  "ltQC" = "ltQC",
  "SolvBlank" = "Blank"
)

#' Classify a sample name via case-insensitive prefix match against
#' SAMPLE_TYPE_PREFIXES; anything unmatched is a regular "Sample".
classify_sample_type <- function(sample_name) {
  upper_name <- toupper(sample_name)
  for (prefix in names(SAMPLE_TYPE_PREFIXES)) {
    if (startsWith(upper_name, toupper(prefix))) {
      return(SAMPLE_TYPE_PREFIXES[[prefix]])
    }
  }
  "Sample"
}

PLATE_TOKEN_PATTERN <- "^Plate(\\d+)$"

#' Pull a "Plate<N>" token out of a hyphen-delimited field, if present.
#'
#' @return list(value = field without the token, plate = "Plate<N>" or NA).
extract_plate <- function(field) {
  parts <- strsplit(field, "-", fixed = TRUE)[[1]]
  matches <- regmatches(parts, regexec(PLATE_TOKEN_PATTERN, parts, ignore.case = TRUE))
  digits <- vapply(matches, function(m) if (length(m) > 0) m[2] else NA_character_, character(1))

  is_plate <- !is.na(digits)
  if (!any(is_plate)) {
    return(list(value = field, plate = NA_character_))
  }

  list(
    value = paste(parts[!is_plate], collapse = "-"),
    plate = paste0("Plate", digits[is_plate][1])
  )
}

#' Parse a single mzML filename into its metadata fields.
#'
#' @param filename Character scalar, just the basename (not full path).
#' @return A one-row data frame, or throws an error if the filename doesn't
#'   match the expected pattern.
parse_mzml_filename <- function(filename) {
  parse_target <- filename
  for (marker in SUPERFLUOUS_FILENAME_MARKERS) {
    parse_target <- sub(marker, "", parse_target, fixed = TRUE)
  }

  m <- regmatches(
    parse_target,
    regexec(MZML_FILENAME_PATTERN, parse_target, ignore.case = TRUE)
  )[[1]]

  if (length(m) == 0) {
    stop(sprintf("Filename does not match expected pattern: %s", filename), call. = FALSE)
  }

  batch_extract <- extract_plate(first_underscore_segment(m[3]))
  sample_extract <- extract_plate(first_underscore_segment(m[6]))

  if (!is.na(batch_extract$plate) && !is.na(sample_extract$plate) &&
      batch_extract$plate != sample_extract$plate) {
    stop(sprintf(
      "Conflicting plate tokens in filename %s: %s (in batch field) vs %s (in sample name field)",
      filename, batch_extract$plate, sample_extract$plate
    ), call. = FALSE)
  }
  plate <- if (!is.na(batch_extract$plate)) batch_extract$plate else sample_extract$plate

  batch <- batch_extract$value
  sample_name <- sample_extract$value
  sample_type <- classify_sample_type(sample_name)

  data.frame(
    filename = filename,
    date = as.Date(m[2]),
    batch = batch,
    plate = plate,
    column = m[4],
    polarity = toupper(m[5]),
    sample_name = sample_name,
    sample_type = sample_type,
    is_qc = sample_type %in% c("sQC", "ltQC"),
    injection_order = as.integer(m[7]),
    needs_review = FALSE,
    parse_error = NA_character_,
    stringsAsFactors = FALSE
  )
}

#' Placeholder row for a filename that doesn't match the pattern: kept in
#' the sheet with `needs_review = TRUE` for manual completion instead of
#' aborting sheet generation. Only the leading date is parsed; everything
#' else is left blank rather than guessed.
#'
#' @param filename Basename.
#' @param error_message What parse_mzml_filename() failed with.
#' @return A one-row data frame, same columns as parse_mzml_filename().
build_unparsed_row <- function(filename, error_message) {
  date_match <- regmatches(filename, regexpr("^\\d{4}-\\d{2}-\\d{2}", filename))
  date <- if (length(date_match) > 0) as.Date(date_match) else as.Date(NA)

  data.frame(
    filename = filename,
    date = date,
    batch = NA_character_,
    plate = NA_character_,
    column = NA_character_,
    polarity = NA_character_,
    sample_name = NA_character_,
    sample_type = NA_character_,
    is_qc = NA,
    injection_order = NA_integer_,
    needs_review = TRUE,
    parse_error = error_message,
    stringsAsFactors = FALSE
  )
}

#' Recursively scan a directory for .mzML files and parse each filename.
#'
#' - Unparseable filenames are kept via `build_unparsed_row()`.
#' - injection_order is the rank of each file's mzML acquisition time. If
#'   any timestamp is unreadable, all files fall back to
#'   `filename_injection_rank()` rather than mixing the two sources.
#'
#' @param raw_dir Raw data directory (may contain subfolders).
#' @return One row per file, including its full `filepath`.
scan_mzml_files <- function(raw_dir) {
  filepaths <- list.files(
    raw_dir,
    pattern = "\\.mzML$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(filepaths) == 0) {
    stop(sprintf("No .mzML files found under: %s", raw_dir), call. = FALSE)
  }

  filenames <- basename(filepaths)

  parsed <- lapply(filenames, function(f) {
    tryCatch(
      parse_mzml_filename(f),
      error = function(e) build_unparsed_row(f, conditionMessage(e))
    )
  })

  needs_review <- vapply(parsed, function(p) p$needs_review, logical(1))
  if (any(needs_review)) {
    msg_fmt <- paste0(
      "%d file(s) didn't match the expected naming pattern -- kept in the sheet ",
      "with blank metadata for manual review (needs_review/parse_error columns), ",
      "include defaulted to FALSE:\n  %s"
    )
    message(sprintf(msg_fmt, sum(needs_review), paste(filenames[needs_review], collapse = "\n  ")))
  }

  result <- do.call(rbind, parsed)
  result$filepath <- filepaths

  n_files <- length(result$filepath)
  message(sprintf("Reading acquisition time and spectrum mode from %d file(s)...", n_files))
  pb <- utils::txtProgressBar(min = 0, max = n_files, style = 3)
  acquisition_times_raw <- numeric(n_files)
  spectrum_modes <- character(n_files)
  for (i in seq_len(n_files)) {
    acquisition_times_raw[i] <- as.numeric(get_mzml_acquisition_time(result$filepath[i]))
    spectrum_modes[i] <- detect_spectrum_mode(result$filepath[i])
    utils::setTxtProgressBar(pb, i)
  }
  close(pb)
  acquisition_times <- as.POSIXct(acquisition_times_raw, origin = "1970-01-01", tz = "UTC")
  result$spectrum_mode <- spectrum_modes

  n_unknown_mode <- sum(is.na(spectrum_modes))
  if (n_unknown_mode > 0) {
    message(sprintf(
      "Spectrum mode (profile/centroid) could not be determined for %d file(s); ",
      n_unknown_mode
    ), "these will be left un-centroided during peak picking.")
  }

  if (all(!is.na(acquisition_times))) {
    message("Using mzML acquisition time for injection order.")
    result$injection_order <- rank(acquisition_times, ties.method = "first")
    result$injection_order_source <- "acquisition_time"
  } else {
    message(
      "Acquisition time unavailable for one or more files; ",
      "falling back to filename-derived injection order for all files."
    )
    result$injection_order <- filename_injection_rank(result)
    result$injection_order_source <- "filename"
  }

  result
}

#' Study-wide injection rank from filename numbers, used when acquisition
#' timestamps aren't available.
#'
#' The filename number restarts in each batch, so it can't be used as-is.
#' Batches are ordered by their earliest date (then name), and files within
#' a batch by date, then filename number.
#'
#' @param parsed Data frame from `scan_mzml_files()` (`batch`, `date`,
#'   filename `injection_order`).
#' @return Integer rank; NA for unparsed files.
filename_injection_rank <- function(parsed) {
  usable <- !is.na(parsed$batch) & !is.na(parsed$injection_order)
  rank_out <- rep(NA_integer_, nrow(parsed))
  if (!any(usable)) {
    return(rank_out)
  }

  p <- parsed[usable, , drop = FALSE]
  date_num <- as.numeric(p$date)
  batch_start <- ave(date_num, p$batch, FUN = function(d) {
    if (all(is.na(d))) NA_real_ else min(d, na.rm = TRUE)
  })
  ord <- order(batch_start, p$batch, date_num, p$injection_order, na.last = TRUE)
  rank_out[which(usable)[ord]] <- seq_along(ord)
  rank_out
}
