#' Profile or centroid mode of an mzML file, from its first `n_bytes`.
#'
#' @return "profile", "centroid", or NA if undetermined.
detect_spectrum_mode <- function(filepath, n_bytes = 200000) {
  tryCatch({
    con <- file(filepath, open = "rb")
    on.exit(close(con))
    raw <- readBin(con, what = "raw", n = n_bytes)
    text <- tolower(rawToChar(raw))

    # MS1's own declaration first: DDA files mix profile MS1, centroid MS2.
    ms1_mode <- ms1_spectrum_mode(text)
    if (!is.na(ms1_mode)) {
      return(ms1_mode)
    }

    has_profile <- grepl("profile", text, fixed = TRUE)
    has_centroid <- grepl("centroid", text, fixed = TRUE)

    if (has_centroid && !has_profile) {
      "centroid"
    } else if (has_profile && !has_centroid) {
      "profile"
    } else {
      NA_character_
    }
  }, error = function(e) NA_character_)
}

#' Mode declared by the first MS1 `<spectrum>` in lower-cased mzML text, via
#' PSI-MS accessions MS:1000511 (ms level), MS:1000127 (centroid) and
#' MS:1000128 (profile); NA if none declares one.
ms1_spectrum_mode <- function(text) {
  blocks <- strsplit(text, "<spectrum ", fixed = TRUE)[[1]][-1]
  for (block in blocks) {
    block <- strsplit(block, "</spectrum>", fixed = TRUE)[[1]][1]
    level <- regmatches(block, regexpr('accession="ms:1000511"[^>]*value="[0-9]+"', block))
    if (length(level) == 0 || sub('.*value="([0-9]+)"', "\\1", level) != "1") {
      next
    }
    is_profile <- grepl('accession="ms:1000128"', block, fixed = TRUE)
    is_centroid <- grepl('accession="ms:1000127"', block, fixed = TRUE)
    if (is_profile != is_centroid) {
      return(if (is_profile) "profile" else "centroid")
    }
  }
  NA_character_
}

#' A sheet's `spectrum_mode` column; NA (unknown, don't centroid) if absent.
get_spectrum_modes <- function(sheet) {
  if ("spectrum_mode" %in% names(sheet)) sheet$spectrum_mode else rep(NA_character_, nrow(sheet))
}

#' Read raw MS data, drop empty spectra (a trailing one crashes obiwarp;
#' github.com/sneumann/xcms/issues/366) and centroid if any file is profile
#' mode (all files are then centroided; mixed modes warn).
#'
#' @param filepaths mzML file paths.
#' @param spectrum_modes "profile"/"centroid"/NA per file.
#' @return An OnDiskMSnExp.
read_raw_data <- function(filepaths, spectrum_modes) {
  raw_data <- MSnbase::readMSData(filepaths, mode = "onDisk")

  n_before <- length(raw_data)
  raw_data <- MSnbase::filterEmptySpectra(raw_data)
  n_removed <- n_before - length(raw_data)
  if (n_removed > 0) {
    message(sprintf(
      "Removed %d completely empty spectrum/spectra (of %d) -- known adjustRtime()/obiwarp crash trigger, see read_raw_data().",
      n_removed, n_before
    ))
  }

  modes_present <- unique(stats::na.omit(spectrum_modes))
  if (length(modes_present) > 1) {
    warning(
      "Mixed profile/centroid files in the same read (",
      paste(modes_present, collapse = ", "),
      "); centroiding will be applied to all of them, which isn't correct ",
      "for files that are already centroided.",
      call. = FALSE
    )
  }

  if ("profile" %in% modes_present) {
    message("Profile-mode data detected; centroiding with MSnbase::pickPeaks()...")
    raw_data <- MSnbase::pickPeaks(raw_data)
  }

  raw_data
}

# Lazy pickPeaks() on on-disk data resolves by name, so MSnbase must be
# attached. Last, so the functions above can be tested without it.
library(MSnbase)
