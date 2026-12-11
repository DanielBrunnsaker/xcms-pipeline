# Per-sample summary of every check the pipeline runs: one row per file in a
# column x polarity group, written as sample_qc.csv. This is the first file
# to open after a run.

#' Add `text` to `notes[where]`, after any note already there.
append_note <- function(notes, where, text) {
  notes[where] <- ifelse(is.na(notes[where]), text, paste0(notes[where], "; ", text))
  notes
}

#' Combine the failed-injection check, the alignment log and the feature
#' table's detected/filled counts into one row per file.
#'
#' Later steps may be missing (`injection_check = stop`, or a group that
#' failed): their columns are then NA.
#'
#' @param injection `check_injections()` result, every file in the group.
#' @param alignment_log `align_group()`'s log, or NULL.
#' @param feature_table `build_feature_table()` result, or NULL.
#' @param final_filepaths Files in the feature table, in column order.
#' @return data.frame, one row per file.
build_sample_qc <- function(injection, alignment_log = NULL, feature_table = NULL, final_filepaths = character(0)) {
  qc <- data.frame(
    sample_label = injection$sample_label,
    batch = injection$batch,
    sample_type = injection$sample_type,
    injection_order = injection$injection_order,
    peak_count = injection$peak_count,
    median_peak_width_s = if (is.null(injection$median_peak_width_s)) NA_real_ else injection$median_peak_width_s,
    injection_ratio = round(injection$ratio, 3),
    injection_status = injection$status,
    alignment_status = NA_character_,
    max_shift_s = NA_real_,
    shift_flagged = NA,
    n_detected = NA_real_,
    n_filled = NA_real_,
    pct_filled = NA_real_,
    in_feature_table = injection$filepath %in% final_filepaths,
    notes = ifelse(injection$status == "failed", injection$reason, NA_character_),
    filepath = injection$filepath,
    stringsAsFactors = FALSE
  )

  if (!is.null(alignment_log)) {
    m <- match(qc$filepath, alignment_log$filepath)
    qc$alignment_status <- alignment_log$status[m]
    qc$max_shift_s <- round(alignment_log$max_shift_s[m], 1)
    qc$shift_flagged <- alignment_log$shift_flagged[m]
    excluded <- qc$alignment_status %in% "excluded"
    qc$notes <- append_note(qc$notes, excluded, paste("alignment failed:", alignment_log$reason[m][excluded]))
    qc$notes <- append_note(qc$notes, qc$shift_flagged %in% TRUE, "large retention-time shift, check alignment")
    # peakGroups: a file with too few peak groups to fit on its own (blanks
    # and failed injections are adjusted anyway).
    few_groups <- qc$alignment_status %in% "adjusted" & qc$sample_type != "Blank" & qc$injection_status != "failed"
    qc$notes <- append_note(qc$notes, few_groups, "few alignment compounds: adjusted from the files around it")
  }

  if (!is.null(feature_table)) {
    counts <- attr(feature_table, "sample_counts")
    m <- match(qc$filepath, final_filepaths)
    qc$n_detected <- counts$n_detected[m]
    qc$n_filled <- counts$n_filled[m]
    qc$pct_filled <- round(100 * qc$n_filled / (qc$n_detected + qc$n_filled), 1)
  }

  qc
}
