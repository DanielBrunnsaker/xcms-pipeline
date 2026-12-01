#' Read the acquisition start time (`startTimeStamp` of the <run> element)
#' from an mzML file. It sits near the top, so only the first chunk is read.
#'
#' @param filepath Path to an .mzML file.
#' @param n_bytes Bytes to read from the start of the file.
#' @return A POSIXct, or NA if not found.
get_mzml_acquisition_time <- function(filepath, n_bytes = 20000) {
  tryCatch({
    con <- file(filepath, open = "rb")
    on.exit(close(con))
    raw <- readBin(con, what = "raw", n = n_bytes)
    text <- rawToChar(raw)

    m <- regmatches(text, regexpr('startTimeStamp="[^"]+"', text))
    if (length(m) == 0) {
      return(NA)
    }

    timestamp_str <- sub('startTimeStamp="([^"]+)"', "\\1", m)
    as.POSIXct(timestamp_str, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")
  }, error = function(e) NA)
}
