# Recompute ONLY the `sample_label` column on an already-generated,
# already-reviewed sample_sheet.xlsx, in place -- for a sheet written before
# disambiguate_sample_names() was fixed to always batch-qualify labels (see
# R/sample_sheet.R). The old logic left sample_label as bare sample_name
# unless two plates in the SAME batch shared a name -- so the normal
# multi-batch case (one "sQC03" per batch, every batch) produced the exact
# same sample_label for every physically different injection, silently
# colliding as feature_table.csv's column names.
#
# Touches nothing else: sample_group/notes/qc_flagged/include/any other
# manually-reviewed column is left exactly as-is. Backed up first (same
# backup_file() every other script uses) so this is trivially reversible.
# picked_peaks.rds's cache key doesn't include sample_label, so this can be
# run mid-run (between groups, or even while another group is still being
# processed) without invalidating any cached peak-picking/alignment work --
# it only affects the LAST step (build_feature_table()) for groups not yet
# done.
#
# Usage:
#   Rscript scripts/fix_sample_labels.R <folder>
#
# <folder>: same one passed to generate_sample_sheet.R / run_peak_picking.R
# (must contain metadata/sample_sheet.xlsx).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/fix_sample_labels.R <folder>", call. = FALSE)
}
folder <- args[1]

source("R/sample_sheet.R")

sheet_path <- file.path(folder, "metadata", "sample_sheet.xlsx")
if (!file.exists(sheet_path)) {
  stop(sprintf("Sample sheet not found: %s", sheet_path), call. = FALSE)
}

sheet <- as.data.frame(readxl::read_excel(sheet_path))

required_cols <- c("batch", "plate", "sample_name", "injection_order")
missing_cols <- setdiff(required_cols, names(sheet))
if (length(missing_cols) > 0) {
  stop(sprintf(
    "Sample sheet is missing column(s) disambiguate_sample_names() needs: %s",
    paste(missing_cols, collapse = ", ")
  ), call. = FALSE)
}

old_labels <- sheet$sample_label
recomputed <- disambiguate_sample_names(sheet)
sheet$sample_label <- recomputed$sample_label

n_changed <- sum(old_labels != sheet$sample_label, na.rm = TRUE)
message(sprintf("%d of %d sample_label value(s) changed.", n_changed, nrow(sheet)))

if (n_changed == 0) {
  message("Nothing to do -- sample_label already matches the current disambiguation logic.")
  quit(save = "no", status = 0)
}

# Re-validate before writing -- confirms the recomputed labels are actually
# unique per column/polarity group (they will be, by construction, but this
# is the same check a live pipeline run would hit, so failing here is
# cheaper than failing hours into a run).
validate_sample_sheet(sheet)

backup_file(sheet_path)
writexl::write_xlsx(sheet, sheet_path)
message(sprintf("Wrote updated sample_label values to: %s", sheet_path))
