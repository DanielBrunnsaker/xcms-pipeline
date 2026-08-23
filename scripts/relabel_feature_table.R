# Regenerate feature_table.csv/peak_table.csv for a group whose alignment
# already completed successfully -- its peaks/xdata.rds is still valid,
# correctly-aligned/corresponded/gap-filled data; only the sample_label
# values baked into its column headers were wrong (see
# disambiguate_sample_names()'s fix in R/sample_sheet.R -- the old logic
# never batch-qualified sample_label, so the same QC name repeating once
# per batch collided as an ambiguous/duplicate column header).
#
# Reloads the saved xdata.rds AS-IS and matches its files back to the
# CURRENT sample sheet by filepath (run scripts/fix_sample_labels.R first
# so that sheet's sample_label values are actually correct) -- never
# re-runs alignment/groupChromPeaks/fillChromPeaks, just rebuilds the two
# output tables from data that was already correct.
#
# Usage:
#   Rscript scripts/relabel_feature_table.R <folder> <group_name>
#
# <folder>: same one passed to run_peak_picking.R (must contain
#   metadata/sample_sheet.xlsx and output/<group_name>/peaks/xdata.rds).
# <group_name>: e.g. RP_NEG.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript scripts/relabel_feature_table.R <folder> <group_name>", call. = FALSE)
}
folder <- args[1]
group_name <- args[2]

source("R/sample_sheet.R")
source("R/peak_picking.R")
library(xcms)

sheet_path <- file.path(folder, "metadata", "sample_sheet.xlsx")
out_dir <- file.path(folder, "output", group_name)
xdata_path <- file.path(out_dir, "peaks", "xdata.rds")

if (!file.exists(sheet_path)) {
  stop(sprintf("Sample sheet not found: %s", sheet_path), call. = FALSE)
}
if (!file.exists(xdata_path)) {
  stop(sprintf(
    "Saved xdata.rds not found: %s (has this group actually finished alignment/correspondence?)",
    xdata_path
  ), call. = FALSE)
}

sheet <- as.data.frame(readxl::read_excel(sheet_path))
validate_sample_sheet(sheet)

message(sprintf("Loading %s ...", xdata_path))
xdata <- readRDS(xdata_path)
filepaths <- xcms::fileNames(xdata)

matched_idx <- match(filepaths, sheet$filepath)
unmatched <- filepaths[is.na(matched_idx)]
if (length(unmatched) > 0) {
  stop(
    "xdata.rds references file(s) not found (by filepath) in the current sample sheet -- ",
    "has the sheet changed since this group was processed?\n  ",
    paste(unmatched, collapse = "\n  "),
    call. = FALSE
  )
}

sample_labels <- sheet$sample_label[matched_idx]
if (any(duplicated(sample_labels))) {
  stop(
    "Corrected sample_label values still collide for this group's files -- ",
    "run scripts/fix_sample_labels.R first (or re-check validate_sample_sheet()'s output).",
    call. = FALSE
  )
}

message(sprintf(
  "Regenerating feature_table.csv/peak_table.csv for %d file(s) in group %s using corrected sample_label values (no realignment, no re-correspondence).",
  length(filepaths), group_name
))

feature_table <- build_feature_table(xdata, sample_labels)

# Back up whatever's already there before overwriting -- this group's
# existing output is otherwise fine, so an overwrite mistake here should
# be trivially reversible, same convention as backup_file()'s other
# callers.
backup_file(file.path(out_dir, "feature_table.csv"))
backup_file(file.path(out_dir, "peaks", "peak_table.csv"))

save_peak_picking_outputs(xdata, feature_table, out_dir, sample_labels)

message("Done -- feature_table.csv/peak_table.csv now use corrected, batch-qualified sample_label column names.")
