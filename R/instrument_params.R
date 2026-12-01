# CentWave starting values and IPO2 search bounds per instrument x column x
# polarity. Edit here to add or tune instruments; unlisted combinations use
# default_ipo2_search_space().
#
# Each entry:
# - starting_values: ppm, peakwidth c(min, max), snthresh, prefilter
#   c(k, int), mzdiff, noise. Seeds the IPO2 search and is used as-is by the
#   QC check.
# - bounds: c(lower, upper) for each searched parameter (min_peakwidth,
#   max_peakwidth, mzdiff, ppm).
# - alignment: fixed obiwarp and peak-density values, used only for a group
#   with too few usable QCs to tune them (R/retgroup_optimization.R):
#     obiwarp = list(binSize, response, gapInit, gapExtend)
#     density = list(bw, binSize)
#   Copy them from a good QC-tuned run's retgroup_params.rds of the same
#   method (README, "What to modify"). NULL: such a group stops instead.

INSTRUMENT_PARAMS <- list(
  MRT = list(
    RP = list(
      # Rounded mean of 3 IPO2 runs on MRT/RP/POS (batches B5W17, B6W18,
      # B7W19). max_peakwidth varied a lot (15.8-36.4); revisit with more
      # batches. NEG reuses the POS values until tuned on its own.
      POS = list(
        starting_values = list(
          ppm = 5, peakwidth = c(3, 28), snthresh = 10,
          prefilter = c(5, 45000), mzdiff = 0.002, noise = 20000
        ),
        bounds = list(
          min_peakwidth = c(0.5, 5), max_peakwidth = c(10, 45),
          mzdiff = c(-0.001, 0.01), ppm = c(1, 25)
        ),
        alignment = NULL # TODO: from a QC-tuned MRT/RP/POS run
      ),
      NEG = list(
        starting_values = list(
          ppm = 5, peakwidth = c(3, 28), snthresh = 10,
          prefilter = c(5, 45000), mzdiff = 0.002, noise = 20000
        ),
        bounds = list(
          min_peakwidth = c(0.5, 5), max_peakwidth = c(10, 45),
          mzdiff = c(-0.001, 0.01), ppm = c(1, 25)
        ),
        alignment = NULL # TODO: from a QC-tuned MRT/RP/NEG run
      )
    ),
    HILIC = list(
      starting_values = list(
        ppm = 10, peakwidth = c(2.5, 30), snthresh = 10,
        prefilter = c(5, 15000), mzdiff = -0.001, noise = 10000
      ),
      bounds = list(
        min_peakwidth = c(0.5, 4), max_peakwidth = c(5, 45),
        # IPO2::optimXCMS() needs the start strictly inside the bounds, so
        # the lower bound sits just below the -0.001 start.
        mzdiff = c(-0.0015, 0.01), ppm = c(5, 18)
      ),
      alignment = NULL # TODO: from a QC-tuned MRT/HILIC run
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

#' Look up the config for an instrument x column x polarity combination
#' (case-insensitive). A column-level entry (like MRT/HILIC) applies to
#' both polarities.
#' - Returns NULL if nothing is configured; the caller uses generic defaults.
#' - Warns on an unknown instrument, column or polarity (likely a typo), but
#'   not on an entry deliberately left NULL (not yet tuned).
#'
#' @param instrument Instrument name (e.g. "MRT"), or NA.
#' @param column Chromatography column (e.g. "RP", "HILIC").
#' @param polarity "POS" or "NEG".
#' @return list(starting_values, bounds), or NULL.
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

  # Column-level entry (no polarity split), e.g. MRT/HILIC.
  if (!is.null(column_entry$starting_values)) {
    return(column_entry)
  }

  # Polarity-specific entry, e.g. MRT/RP/POS (may be NULL: not yet tuned).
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

#' Flatten a CentWaveParam into a one-row data.frame, for readable summaries
#' (e.g. batch_centwave_params.csv).
#'
#' @param centwave_param An xcms::CentWaveParam.
centwave_param_to_row <- function(centwave_param) {
  data.frame(
    ppm = centwave_param@ppm,
    min_peakwidth = centwave_param@peakwidth[1],
    max_peakwidth = centwave_param@peakwidth[2],
    snthresh = centwave_param@snthresh,
    prefilter_k = centwave_param@prefilter[1],
    prefilter_int = centwave_param@prefilter[2],
    mzdiff = centwave_param@mzdiff,
    noise = centwave_param@noise,
    stringsAsFactors = FALSE
  )
}

#' Build a CentWaveParam from a config's `starting_values`; other fields keep
#' xcms defaults.
#'
#' @param starting_values `starting_values` list from an INSTRUMENT_PARAMS entry.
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

#' Alignment/correspondence parameters from an `alignment` entry (see file
#' header), in the shape `run_retgroup_optimization()` returns. Also builds
#' the IPO-tuned result, so tuned and fixed values are used the same way.
#'
#' @param alignment list(obiwarp = list(binSize, response, gapInit,
#'   gapExtend), density = list(bw, binSize)).
#' @return list(obiwarp = ObiwarpParam, density_bounds = list(bw, binSize)).
build_alignment_params <- function(alignment) {
  list(
    obiwarp = do.call(xcms::ObiwarpParam, alignment$obiwarp),
    density_bounds = alignment$density[c("bw", "binSize")]
  )
}

#' Convert a config entry into the inputs `IPO2::optimXCMS()` expects. The
#' bounds names already match its `optimVars` names.
#'
#' @param instrument_config Entry from `get_instrument_params()`.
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
