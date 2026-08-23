# Assembly of the sample sheet written for manual review.

#' Copy a file to a timestamped backup path before it gets overwritten, if
#' it exists. Guards against silently clobbering manual edits (sample_group,
#' notes, QC review, ...) when a script re-writes the same sheet path.
#'
#' @param path Path to the file that's about to be overwritten.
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

#' Build a globally-unique, human-readable `sample_label` for every row --
#' this is the identifier used downstream as `feature_table.csv`'s column
#' names (see `build_feature_table()`), so it must never collide across
#' the WHOLE sheet, not just within one batch: the same sample_type/
#' sample_name repeating once per batch (e.g. one "sQC03" in every batch)
#' is the NORMAL case for a multi-batch study, not an edge case -- an
#' unqualified label would silently collide across every batch that has
#' one, corrupting the feature table's column headers (two physically
#' different injections sharing one ambiguous or, after a CSV round-trip's
#' auto-renaming, untraceable column name).
#'
#' Layered, in increasing order of how unusual the input has to be to
#' reach that layer -- each layer is a fallback for the previous one
#' failing to guarantee uniqueness, not an alternative to it:
#' 1. `batch-sample_name` (e.g. "B9W21-sQC03") -- covers the normal case.
#' 2. Within a batch, if `sample_name` still repeats (e.g. two physical
#'    plates both injecting "sQC01" in the same batch), insert the plate --
#'    real plate token if parsed, else a synthetic "Plate1"/"Plate2"/...
#'    assigned by chronological injection_order (matches the reference
#'    pipeline's own convention for this exact case).
#' 3. Any label STILL duplicated after (1)+(2) -- e.g. the same real plate
#'    value recorded for two rows in one batch, so (2) doesn't actually
#'    separate them -- gets that row's `injection_order` appended. Only
#'    ever invoked to break a tie within a single already-batch-qualified
#'    label, so it only needs to be unique WITHIN that batch, not globally.
#' 4. Absolute backstop: `make.unique()` over the whole vector. Only fires
#'    if (1)-(3) still left a collision (e.g. duplicate injection_order
#'    too) -- guarantees mathematical uniqueness regardless of how
#'    malformed the input metadata turns out to be, rather than trusting
#'    the hierarchy above to always be sufficient on its own.
#'
#' A heuristic in the sense that a wrong/synthetic plate guess is possible
#' (kept in a separate `sample_label` column, not overwriting `sample_name`/
#' `plate`, so it's easy to spot and fix during review) -- but the
#' uniqueness of the result itself is guaranteed, not just likely.
#'
#' @param parsed Data frame as returned by `scan_mzml_files()`.
#' @return The same data frame with a new `sample_label` column.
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

  # Layer 3 -- injection_order is a true rank with no ties WITHIN a batch,
  # so appending it always breaks a same-batch collision that (1)+(2)
  # didn't (e.g. an identical real plate value recorded on both rows).
  still_dup <- duplicated(label) | duplicated(label, fromLast = TRUE)
  label[still_dup] <- paste0(label[still_dup], "-run", parsed$injection_order[still_dup])

  # Layer 4 -- absolute backstop, not expected to ever actually fire given
  # (1)-(3), but cheap insurance against metadata malformed enough to slip
  # past all three (e.g. duplicate injection_order too).
  label <- make.unique(label, sep = "-dup")

  parsed$sample_label <- label
  parsed
}

#' Build the sample sheet data frame from parsed mzML filename metadata.
#'
#' Adds columns that can't be derived from the filename (left blank for the
#' user to fill in during manual review) and sorts rows for easy checking.
#'
#' `include` defaults to FALSE (not the usual TRUE) for `needs_review` rows
#' -- a file whose name couldn't be parsed at all has no reliable
#' batch/column/polarity/sample_type, so it shouldn't silently enter QC
#' checking or peak picking until someone's filled those in by hand and
#' flipped `include` back on.
#'
#' @param parsed Data frame as returned by `scan_mzml_files()`.
#' @return A data frame ready to be written to Excel.
build_sample_sheet <- function(parsed) {
  parsed <- disambiguate_sample_names(parsed)
  parsed$instrument <- NA_character_
  parsed$sample_group <- NA_character_
  parsed$notes <- NA_character_
  parsed$include <- !parsed$needs_review

  parsed <- parsed[order(parsed$column, parsed$polarity, parsed$batch_plate, parsed$injection_order), ]

  parsed[, c(
    "filepath", "filename", "needs_review", "parse_error", "date", "batch",
    "plate", "batch_plate", "column", "polarity", "sample_name",
    "sample_label", "sample_type", "is_qc", "injection_order",
    "injection_order_source", "spectrum_mode", "instrument", "sample_group",
    "notes", "include"
  )]
}

#' Get a sheet's `include` values, defaulting to TRUE for every row if the
#' column doesn't exist (e.g. a hand-made sheet, or one generated before
#' this existed) or is blank for a given row — inclusion is opt-out, not
#' opt-in, so absence never silently excludes anything.
#'
#' @param sheet Sample sheet rows (or a subset).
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

#' Validate that a sample sheet has what the peak-picking pipeline needs.
#'
#' The sheet may have been produced by `generate_sample_sheet()` or supplied
#' by hand, so this checks the columns the pipeline actually depends on
#' rather than assuming any particular origin.
#'
#' @param sheet Data frame read from a sample sheet Excel file.
validate_sample_sheet <- function(sheet) {
  required_cols <- c(
    "filepath", "column", "polarity", "sample_name", "sample_label",
    "sample_type", "is_qc", "injection_order"
  )
  missing_cols <- setdiff(required_cols, names(sheet))
  if (length(missing_cols) > 0) {
    stop(
      "Sample sheet is missing required column(s): ", paste(missing_cols, collapse = ", "),
      ". Required columns: ", paste(required_cols, collapse = ", "),
      call. = FALSE
    )
  }

  if (!is.character(sheet$filepath)) {
    stop("Sample sheet column `filepath` must be character.", call. = FALSE)
  }
  if (!is.character(sheet$sample_name)) {
    stop("Sample sheet column `sample_name` must be character.", call. = FALSE)
  }
  if (!is.character(sheet$sample_label)) {
    stop("Sample sheet column `sample_label` must be character.", call. = FALSE)
  }
  if (!is.character(sheet$sample_type)) {
    stop("Sample sheet column `sample_type` must be character.", call. = FALSE)
  }
  if (!is.logical(sheet$is_qc)) {
    stop("Sample sheet column `is_qc` must be logical (TRUE/FALSE).", call. = FALSE)
  }
  if (!is.numeric(sheet$injection_order)) {
    stop("Sample sheet column `injection_order` must be numeric.", call. = FALSE)
  }

  missing_files <- sheet$filepath[!file.exists(sheet$filepath)]
  if (length(missing_files) > 0) {
    stop(
      "Sample sheet references file(s) that don't exist on disk:\n  ",
      paste(missing_files, collapse = "\n  "),
      call. = FALSE
    )
  }

  # sample_label becomes feature_table.csv's column names (see
  # build_feature_table()) -- a collision here doesn't error loudly, it
  # silently produces ambiguous/duplicate column headers that a later CSV
  # re-read auto-renames (".1", ".2", ...), permanently losing which file
  # a column actually came from. disambiguate_sample_names() guarantees
  # uniqueness for a sheet it generated, but this also has to catch a
  # hand-edited or hand-made sheet where that guarantee doesn't hold --
  # checked per column/polarity group (what actually becomes one feature
  # table) among only the rows that will actually be processed
  # (get_included()), so an excluded/needs_review row never trips this.
  included <- get_included(sheet)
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
