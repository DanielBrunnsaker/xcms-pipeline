# One-off migration: rebuild a finished group's feature and peak tables with
# the current sheet's sample_label values (run fix_sample_labels.R first).
# Reuses the saved peaks/xdata.rds; nothing is realigned or regrouped.
#
# Usage:
#   Rscript scripts/relabel_feature_table.R <folder> <group_name>
#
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

sheet <- read_sample_sheet(sheet_path)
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

feature_table <- build_feature_table(xdata, sample_labels, sheet$sample_type[matched_idx])

# Back up the existing tables before overwriting.
backup_file(file.path(out_dir, "feature_table.csv"))
backup_file(file.path(out_dir, "peaks", "peak_table.csv"))

save_peak_picking_outputs(xdata, feature_table, out_dir, sample_labels)

message("Done -- feature_table.csv/peak_table.csv now use corrected, batch-qualified sample_label column names.")
