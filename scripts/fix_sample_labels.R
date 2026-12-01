# One-off migration: recompute only the `sample_label` column of an existing
# sheet with the current disambiguate_sample_names() (older sheets didn't
# batch-qualify labels, so they collided across batches). All other columns
# are left as-is, and the sheet is backed up first. Doesn't invalidate any
# cached peak picking or alignment.
#
# Usage:
#   Rscript scripts/fix_sample_labels.R <folder>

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

sheet <- read_sample_sheet(sheet_path)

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

# Same check a pipeline run does, so a problem shows up now, not hours in.
validate_sample_sheet(sheet)

backup_file(sheet_path)
writexl::write_xlsx(sheet, sheet_path)
message(sprintf("Wrote updated sample_label values to: %s", sheet_path))
