# centWave starting values and IPO2 search bounds per instrument x column x
# polarity; unlisted combinations use default_ipo2_search_space().
#
# - starting_values: seed the IPO2 search; used as-is by the QC check.
#   noise, prefilter and snthresh aren't searched (DEVELOPMENT.md).
# - bounds: c(lower, upper) per searched parameter.
# - density (optional): list(bw, binSize) for a group with too few QCs to
#   tune grouping; unset, such a group stops (README, "What to modify").

INSTRUMENT_PARAMS <- list(
  MRT = list(
    RP = list(
      # Peak shape: rounded mean of 3 IPO2 runs on RP POS; NEG reuses it.
      # noise/prefilter: blank noise floor, 2026-12-10 (NEG's is about half).
      POS = list(
        starting_values = list(
          ppm = 5, peakwidth = c(3, 28), snthresh = 10,
          prefilter = c(5, 45000), mzdiff = 0.002, noise = 20000
        ),
        bounds = list(
          min_peakwidth = c(0.5, 5), max_peakwidth = c(10, 45),
          mzdiff = c(-0.001, 0.01), ppm = c(1, 25)
        ),
        density = NULL # TODO: from a QC-tuned MRT/RP/POS run
      ),
      NEG = list(
        starting_values = list(
          ppm = 5, peakwidth = c(3, 28), snthresh = 10,
          prefilter = c(5, 25000), mzdiff = 0.002, noise = 10000
        ),
        bounds = list(
          min_peakwidth = c(0.5, 5), max_peakwidth = c(10, 45),
          mzdiff = c(-0.001, 0.01), ppm = c(1, 25)
        ),
        density = NULL # TODO: from a QC-tuned MRT/RP/NEG run
      )
    ),
    HILIC = list(
      # noise/prefilter: blank noise floor, HILIC POS, 2026-12-10.
      # Peak width and ppm: IPO2 result on HILIC POS, 2026-12-10, with the
      # bounds it reached widened. min_peakwidth stops at the median HILIC
      # peak width (6 s); max_peakwidth starts above it.
      starting_values = list(
        ppm = 16, peakwidth = c(4, 28), snthresh = 10,
        prefilter = c(5, 15000), mzdiff = -0.001, noise = 10000
      ),
      bounds = list(
        min_peakwidth = c(0.5, 6), max_peakwidth = c(10, 45),
        # optimXCMS() needs the start strictly inside the bounds.
        mzdiff = c(-0.0015, 0.01), ppm = c(5, 25)
      ),
      density = NULL # TODO: from a QC-tuned MRT/HILIC run
    )
  ),
  SynaptXS = list(
    RP = list(
      POS = NULL,
      NEG = NULL
    ),
    HILIC = list(
      POS = NULL,
      NEG = NULL
    )
  )
)

#' The group's `instrument` value, or NA if missing or unfilled.
#'
#' @param sheet Sample sheet rows for a group.
group_instrument <- function(sheet) {
  if (!"instrument" %in% names(sheet)) {
    return(NA_character_)
  }
  values <- unique(stats::na.omit(sheet$instrument))
  if (length(values) == 0) NA_character_ else values[1]
}

#' Config for an instrument x column x polarity (case-insensitive); a
#' column-level entry applies to both polarities. Warns on unknown names
#' (likely typos), not on entries left NULL (not yet tuned).
#'
#' @param instrument Instrument name, or NA.
#' @param column,polarity e.g. "RP", "POS".
#' @return An INSTRUMENT_PARAMS entry, or NULL.
get_instrument_params <- function(instrument, column, polarity) {
  if (is.na(instrument)) {
    return(NULL)
  }

  instrument_match <- names(INSTRUMENT_PARAMS)[toupper(names(INSTRUMENT_PARAMS)) == toupper(instrument)]
  if (length(instrument_match) == 0) {
    warning(sprintf(
      "instrument '%s' doesn't match any entry in INSTRUMENT_PARAMS (%s); using IPO2 defaults.",
      instrument, paste(names(INSTRUMENT_PARAMS), collapse = ", ")
    ), call. = FALSE)
    return(NULL)
  }
  instrument_entry <- INSTRUMENT_PARAMS[[instrument_match[1]]]

  column_match <- names(instrument_entry)[toupper(names(instrument_entry)) == toupper(column)]
  if (length(column_match) == 0) {
    warning(sprintf(
      "column '%s' doesn't match any configured column for instrument '%s' (%s); using IPO2 defaults.",
      column, instrument, paste(names(instrument_entry), collapse = ", ")
    ), call. = FALSE)
    return(NULL)
  }
  column_entry <- instrument_entry[[column_match[1]]]

  # Column-level entry (no polarity split).
  if (!is.null(column_entry$starting_values)) {
    return(column_entry)
  }

  # Polarity entry (NULL: not yet tuned).
  polarity_match <- names(column_entry)[toupper(names(column_entry)) == toupper(polarity)]
  if (length(polarity_match) > 0) {
    return(column_entry[[polarity_match[1]]])
  }

  warning(sprintf(
    "polarity '%s' doesn't match any configured polarity for %s/%s (%s); using IPO2 defaults.",
    polarity, instrument, column, paste(names(column_entry), collapse = ", ")
  ), call. = FALSE)
  NULL
}

#' CentWaveParam from a config's `starting_values`; other fields keep xcms
#' defaults.
build_centwave_param <- function(starting_values) {
  sv <- starting_values
  xcms::CentWaveParam(
    ppm = sv$ppm,
    peakwidth = sv$peakwidth,
    snthresh = sv$snthresh,
    prefilter = sv$prefilter,
    mzdiff = sv$mzdiff,
    noise = sv$noise
  )
}

#' Inputs for `IPO2::optimXCMS()` from a get_instrument_params() entry; the
#' bounds' names are its `optimVars`.
#'
#' @return list(cwParam, optimVars, lower, upper).
build_ipo2_search_space <- function(instrument_config) {
  b <- instrument_config$bounds

  list(
    cwParam = build_centwave_param(instrument_config$starting_values),
    optimVars = names(b),
    lower = vapply(b, `[`, numeric(1), 1),
    upper = vapply(b, `[`, numeric(1), 2)
  )
}

#' Generic search space for unconfigured combinations (the starting ranges
#' wmoldham/IPO2 suggests; CarlBrunius/IPO2 has no built-in defaults).
default_ipo2_search_space <- function() {
  build_ipo2_search_space(list(
    starting_values = list(
      ppm = 25, peakwidth = c(20, 50), snthresh = 100,
      prefilter = c(3, 10000), mzdiff = -0.001, noise = 0
    ),
    bounds = list(
      min_peakwidth = c(12, 28), max_peakwidth = c(35, 65),
      # Start must be strictly inside the bounds (see MRT/HILIC).
      mzdiff = c(-0.0015, 0.01), ppm = c(17, 32)
    )
  ))
}
