# Sample sheet: generation for manual review, reading, validation, and small
# helpers every script uses.

# Valid `sample_type` values (validate_sample_sheet()).
SAMPLE_TYPES <- c("Sample", "sQC", "ltQC", "Blank")

#' `qc_flagged` with NULL (no column) or NA read as FALSE: flagging is opt-in.
#'
#' @param n Number of rows, used when `qc_flagged` is NULL.
qc_flags <- function(qc_flagged, n) {
  if (is.null(qc_flagged)) {
    return(rep(FALSE, n))
  }
  qc_flagged[is.na(qc_flagged)] <- FALSE
  qc_flagged
}

#' Up to `k` positions spread evenly over `1..n`, first and last included.
spread_indices <- function(n, k) {
  unique(round(seq(1, n, length.out = min(k, n))))
}

#' Copy a file to a timestamped backup before it is overwritten (no-op if it
#' doesn't exist).
backup_file <- function(path) {
  if (!file.exists(path)) {
    return(invisible(NULL))
  }

  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  backup_path <- sub("(\\.[^.]+)$", paste0("_backup_", timestamp, "\\1"), path)
  file.copy(path, backup_path)
  message(sprintf("Backed up existing file to: %s", backup_path))
  invisible(backup_path)
}

#' Add a unique, readable `sample_label` (feature_table.csv's column names):
#' `batch-sample_name`; a name repeated within a batch gets its plate token
#' (or "Plate1"/"Plate2" by injection order); labels still duplicated get
#' "-run<injection_order>", then `make.unique()`.
#'
#' @param parsed Data frame from `scan_mzml_files()`.
#' @return `parsed` with a `sample_label` column.
disambiguate_sample_names <- function(parsed) {
  label <- paste0(parsed$batch, "-", parsed$sample_name)

  for (idx in split(seq_len(nrow(parsed)), parsed$batch)) {
    batch_names <- parsed$sample_name[idx]
    dup_names <- unique(batch_names[duplicated(batch_names)])

    for (name in dup_names) {
      name_idx <- idx[batch_names == name]
      name_idx <- name_idx[order(parsed$injection_order[name_idx])]

      for (i in seq_along(name_idx)) {
        row_i <- name_idx[i]
        plate_label <- if (!is.na(parsed$plate[row_i])) parsed$plate[row_i] else paste0("Plate", i)
        label[row_i] <- paste0(parsed$batch[row_i], "-", plate_label, "-", parsed$sample_name[row_i])
      }
    }
  }

  # injection_order has no ties within a batch.
  still_dup <- duplicated(label) | duplicated(label, fromLast = TRUE)
  label[still_dup] <- paste0(label[still_dup], "-run", parsed$injection_order[still_dup])

  # Backstop for malformed metadata.
  label <- make.unique(label, sep = "-dup")

  parsed$sample_label <- label
  parsed
}

#' Sample sheet from parsed filenames: adds columns for manual review and
#' sorts rows. Unparsed rows get `include = FALSE`.
#'
#' @param parsed Data frame from `scan_mzml_files()`.
build_sample_sheet <- function(parsed) {
  parsed <- disambiguate_sample_names(parsed)
  parsed$instrument <- NA_character_
  parsed$sample_group <- NA_character_
  parsed$notes <- NA_character_
  parsed$include <- !parsed$needs_review
  # For downstream plate-level batch correction.
  parsed$batch_plate <- ifelse(is.na(parsed$plate), parsed$batch, paste(parsed$batch, parsed$plate, sep = "_"))

  # injection_order is study-wide; batch names sort wrongly as text (B10 < B2).
  parsed <- parsed[order(parsed$column, parsed$polarity, parsed$injection_order), ]

  parsed[, c(
    "filepath", "filename", "needs_review", "parse_error", "date", "batch",
    "plate", "batch_plate", "column", "polarity", "sample_name",
    "sample_label", "sample_type", "is_qc", "injection_order",
    "injection_order_source", "spectrum_mode", "instrument", "sample_group",
    "notes", "include"
  )]
}

#' Read a sample sheet; use this everywhere. readxl guesses column types from
#' the first 1000 rows, so a text column blank there would be read as NA
#' (and written back so); `guess_max = 1e6` checks every row.
read_sample_sheet <- function(path) {
  as.data.frame(readxl::read_excel(path, guess_max = 1e6))
}

#' `include` per row; a missing column or blank cell means TRUE.
get_included <- function(sheet) {
  if (!"include" %in% names(sheet)) {
    return(rep(TRUE, nrow(sheet)))
  }
  included <- as.logical(sheet$include)
  included[is.na(included)] <- TRUE
  included
}

#' Scan `raw_dir` and write the sample sheet to `out_path`, backing up any
#' existing one.
generate_sample_sheet <- function(raw_dir, out_path) {
  parsed <- scan_mzml_files(raw_dir)
  sheet <- build_sample_sheet(parsed)

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  backup_file(out_path)
  writexl::write_xlsx(sheet, out_path)

  message(sprintf("Wrote sample sheet with %d rows to: %s", nrow(sheet), out_path))
  invisible(sheet)
}

#' Stop unless the sheet has the required columns and types and, for included
#' rows, filled required fields, a known `sample_type`, existing files and
#' unique `sample_label`s per column/polarity group.
validate_sample_sheet <- function(sheet) {
  required_cols <- c(
    "filepath", "batch", "column", "polarity", "sample_name", "sample_label",
    "sample_type", "injection_order"
  )
  missing_cols <- setdiff(required_cols, names(sheet))
  if (length(missing_cols) > 0) {
    stop(
      "Sample sheet is missing required column(s): ", paste(missing_cols, collapse = ", "),
      ". Required columns: ", paste(required_cols, collapse = ", "),
      call. = FALSE
    )
  }

  for (col in c("filepath", "sample_name", "sample_label", "sample_type")) {
    if (!is.character(sheet[[col]])) {
      stop(sprintf("Sample sheet column `%s` must be character.", col), call. = FALSE)
    }
  }
  if (!is.numeric(sheet$injection_order)) {
    stop("Sample sheet column `injection_order` must be numeric.", call. = FALSE)
  }

  # Excluded rows may be incomplete or point at deleted files.
  included <- get_included(sheet)
  stop_on_rows <- function(bad, problem) {
    if (any(bad)) {
      stop(sprintf(
        "%d included row(s) %s (fix them, or set include = FALSE):\n  %s",
        sum(bad), problem, paste(sheet$filepath[bad], collapse = "\n  ")
      ), call. = FALSE)
    }
  }
  stop_on_rows(included & !stats::complete.cases(sheet[, required_cols]), "have a blank required field")
  stop_on_rows(
    included & !sheet$sample_type %in% SAMPLE_TYPES,
    sprintf("have a sample_type other than %s", paste(SAMPLE_TYPES, collapse = "/"))
  )
  stop_on_rows(included & !file.exists(sheet$filepath), "reference a file that doesn't exist on disk")

  # One feature table per column/polarity group; labels are its column names.
  if (any(included)) {
    group_key <- paste(sheet$column[included], sheet$polarity[included], sheet$sample_label[included], sep = "|||")
    dup <- duplicated(group_key) | duplicated(group_key, fromLast = TRUE)
    if (any(dup)) {
      dup_rows <- which(included)[dup]
      stop(
        "Sample sheet has duplicate sample_label within the same column/polarity group ",
        "(would collide as feature_table.csv column names):\n  ",
        paste(sprintf(
          "%s (column=%s, polarity=%s): %s",
          sheet$sample_label[dup_rows], sheet$column[dup_rows], sheet$polarity[dup_rows], sheet$filepath[dup_rows]
        ), collapse = "\n  "),
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}
