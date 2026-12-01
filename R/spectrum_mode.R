#' Detect whether an mzML file is profile or centroid mode, from the first
#' `n_bytes` of the file.
#'
#' @param filepath Path to an .mzML file.
#' @param n_bytes How many bytes to read from the start of the file.
#' @return "profile", "centroid", or NA if undetermined.
detect_spectrum_mode <- function(filepath, n_bytes = 200000) {
  tryCatch({
    con <- file(filepath, open = "rb")
    on.exit(close(con))
    raw <- readBin(con, what = "raw", n = n_bytes)
    text <- tolower(rawToChar(raw))

    # Prefer the first MS1 spectrum's own declaration: DDA files often have
    # profile MS1 + centroid MS2, so both words appear in the file.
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

#' Spectrum mode declared by the first MS1 `<spectrum>` in a chunk of mzML
#' text, via PSI-MS accessions: MS:1000511 (ms level), MS:1000127 (centroid
#' spectrum), MS:1000128 (profile spectrum).
#'
#' @param text Lower-cased mzML text (a prefix of the file is enough).
#' @return "profile", "centroid", or NA if no MS1 spectrum declares one.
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

#' A sheet's `spectrum_mode` column, or NA for every row if it has none
#' (NA means "unknown, don't centroid").
#'
#' @param sheet Sample sheet rows.
get_spectrum_modes <- function(sheet) {
  if ("spectrum_mode" %in% names(sheet)) sheet$spectrum_mode else rep(NA_character_, nrow(sheet))
}

#' Read raw MS data, drop empty spectra, and centroid if any file is
#' profile mode.
#'
#' - Empty spectra are removed because a trailing one crashes obiwarp
#'   alignment ("subscript out of bounds", github.com/sneumann/xcms/issues/366);
#'   filtering them is the maintainers' suggested workaround.
#' - Mixed profile/centroid input gets a warning: centroiding is applied to
#'   all files, which distorts the already-centroided ones.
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

# pickPeaks() on on-disk data is applied lazily, by the function name
# "pickPeaks", which only resolves with MSnbase attached. Kept last so the
# functions above can be sourced and tested without MSnbase installed.
library(MSnbase)
