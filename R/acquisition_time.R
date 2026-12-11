#' Acquisition start time (`startTimeStamp`) of an mzML file. It sits near
#' the top, so only the first `n_bytes` are read.
#'
#' @return POSIXct, or NA if not found.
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
