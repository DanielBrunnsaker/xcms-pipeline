# Generate a starting sample sheet from mzML filenames. Review it by hand
# before running the pipeline.
#
# Usage:
#   Rscript scripts/generate_sample_sheet.R <folder>
#
# <folder> holds the .mzML files (subfolders are fine). Writes
# <folder>/metadata/sample_sheet.xlsx.

source("R/acquisition_time.R")
source("R/spectrum_mode.R")
source("R/filename_parsing.R")
source("R/sample_sheet.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript scripts/generate_sample_sheet.R <folder>", call. = FALSE)
}
folder <- args[1]

if (!dir.exists(folder)) {
  stop(sprintf("Folder does not exist: %s", folder), call. = FALSE)
}

out_path <- file.path(folder, "metadata", "sample_sheet.xlsx")

generate_sample_sheet(folder, out_path)

message(
  "\nNext step: open the sample sheet, review the parsed metadata, and fill ",
  "in `sample_group` (and any `notes`) before running run_peak_picking.R."
)
