# Assembly of the sample sheet written for manual review, plus two small
# helpers shared by the rest of the pipeline (every script sources this
# file first).

#' Every `sample_type` the pipeline knows. Anything else in an included row
#' is rejected by `validate_sample_sheet()`.
SAMPLE_TYPES <- c("Sample", "sQC", "ltQC", "Blank")

#' A `qc_flagged` vector with NULL (column absent) or NA read as FALSE --
#' flagging is opt-in, so a sheet that never went through
#' check_qc_quality.R excludes nothing.
#'
#' @param qc_flagged The `qc_flagged` column, or NULL.
#' @param n Number of rows (used when `qc_flagged` is NULL).
qc_flags <- function(qc_flagged, n) {
  if (is.null(qc_flagged)) {
    return(rep(FALSE, n))
  }
  qc_flagged[is.na(qc_flagged)] <- FALSE
  qc_flagged
}

#' Positions of up to `k` items spread evenly over `1..n`, first and last
#' included -- how files are spread across injection order wherever a
#' subset is picked.
spread_indices <- function(n, k) {
  unique(round(seq(1, n, length.out = min(k, n))))
}

#' Copy a file to a timestamped backup before it gets overwritten, so manual
#' edits to the sheet are never lost.
#'
#' @param path File about to be overwritten (no-op if it doesn't exist).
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

#' Build a unique, readable `sample_label` for every row. It becomes the
#' column names of feature_table.csv, so it must not collide anywhere in the
#' sheet. The same QC name repeating once per batch is the normal case.
#'
#' Each step only applies if the previous one left duplicates:
#' 1. `batch-sample_name`, e.g. "B9W21-sQC03".
#' 2. Same name twice within a batch (two plates): insert the plate token,
#'    or a synthetic "Plate1"/"Plate2" by injection order.
#' 3. Still duplicated: append injection_order.
#' 4. Backstop: `make.unique()`.
#'
#' A guessed plate can be wrong, but it only affects `sample_label`, so
#' it's easy to spot and fix during review.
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

  # Step 3: injection_order has no ties within a batch.
  still_dup <- duplicated(label) | duplicated(label, fromLast = TRUE)
  label[still_dup] <- paste0(label[still_dup], "-run", parsed$injection_order[still_dup])

  # Step 4: backstop for badly malformed metadata.
  label <- make.unique(label, sep = "-dup")

  parsed$sample_label <- label
  parsed
}

#' Build the sample sheet from parsed filename metadata: add blank columns
#' for manual review and sort the rows.
#'
#' Unparsed (`needs_review`) rows get `include = FALSE` until someone fills
#' in their metadata by hand.
#'
#' @param parsed Data frame from `scan_mzml_files()`.
#' @return A data frame ready to be written to Excel.
build_sample_sheet <- function(parsed) {
  parsed <- disambiguate_sample_names(parsed)
  parsed$instrument <- NA_character_
  parsed$sample_group <- NA_character_
  parsed$notes <- NA_character_
  parsed$include <- !parsed$needs_review
  # Not used here; for downstream plate-level batch correction.
  parsed$batch_plate <- ifelse(is.na(parsed$plate), parsed$batch, paste(parsed$batch, parsed$plate, sep = "_"))

  # injection_order is a study-wide chronological rank, so it alone orders
  # rows within a column/polarity group. Don't sort by batch name: as text,
  # "B10" sorts before "B2".
  parsed <- parsed[order(parsed$column, parsed$polarity, parsed$injection_order), ]

  parsed[, c(
    "filepath", "filename", "needs_review", "parse_error", "date", "batch",
    "plate", "batch_plate", "column", "polarity", "sample_name",
    "sample_label", "sample_type", "is_qc", "injection_order",
    "injection_order_source", "spectrum_mode", "instrument", "sample_group",
    "notes", "include"
  )]
}

#' Read a sample sheet from Excel. All scripts should read the sheet
#' through this.
#'
#' By default readxl guesses column types from the first 1000 rows only. A
#' text column that is blank there (`plate`, `notes`, ...) is read as
#' logical and its later values become NA, which scripts that write the
#' sheet back would make permanent. `guess_max = 1e6` checks every row.
#'
#' @param path Path to the .xlsx file.
#' @return A data.frame.
read_sample_sheet <- function(path) {
  as.data.frame(readxl::read_excel(path, guess_max = 1e6))
}

#' Get a sheet's `include` values. A missing column or blank cell means
#' TRUE: inclusion is opt-out.
#'
#' @param sheet Sample sheet rows.
get_included <- function(sheet) {
  if (!"include" %in% names(sheet)) {
    return(rep(TRUE, nrow(sheet)))
  }
  included <- as.logical(sheet$include)
  included[is.na(included)] <- TRUE
  included
}

#' Generate and write the sample sheet for a project.
#'
#' @param raw_dir Path to the project's raw data directory.
#' @param out_path Path to write the sample sheet Excel file to.
generate_sample_sheet <- function(raw_dir, out_path) {
  parsed <- scan_mzml_files(raw_dir)
  sheet <- build_sample_sheet(parsed)

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  backup_file(out_path)
  writexl::write_xlsx(sheet, out_path)

  message(sprintf("Wrote sample sheet with %d rows to: %s", nrow(sheet), out_path))
  invisible(sheet)
}

#' Check that a sample sheet (generated or hand-made) has what the pipeline
#' needs: required columns and types, and for included rows: no blank
#' required fields, a known `sample_type`, existing files, and unique
#' `sample_label`s within each column/polarity group.
#'
#' @param sheet Data frame read from a sample sheet.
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

  # Excluded rows may be incomplete (e.g. unparsed filenames) or point at
  # deleted files.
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

  # sample_label becomes the feature table's column names, so a duplicate
  # would silently make columns ambiguous. Checked per column/polarity
  # group (one feature table each).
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
