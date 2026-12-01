# Shared BiocParallel backend for all parallel steps.
#
# SnowParam (socket workers), not MulticoreParam (fork): MulticoreParam hits
# a BiocParallel bug here ("wrong args for environment subassignment"), and
# fork() doesn't exist on Windows.

#' Worker count for parallel steps: `XCMS_PIPELINE_CORES` if set, otherwise
#' all detected cores minus `headroom`.
#'
#' @param headroom Cores to leave free when no override is set.
default_worker_count <- function(headroom = 2) {
  override <- Sys.getenv("XCMS_PIPELINE_CORES", unset = NA)
  if (!is.na(override)) {
    n <- suppressWarnings(as.integer(override))
    if (!is.na(n) && n >= 1) {
      return(n)
    }
    warning(sprintf(
      "XCMS_PIPELINE_CORES=%s is not a valid positive integer; ignoring.", override
    ), call. = FALSE)
  }

  max(1, parallel::detectCores() - headroom)
}

#' SnowParam backend with `workers` workers, capped at
#' `default_worker_count()` so `XCMS_PIPELINE_CORES` limits every step.
#'
#' @param workers Worker count; memory-heavy full-group steps ask for fewer
#'   (see `align_group()`, `correspond_and_fill()`).
bp_workers <- function(workers = default_worker_count()) {
  BiocParallel::SnowParam(workers = min(workers, default_worker_count()), progressbar = TRUE)
}

# Also register SnowParam as the session default: calls that take no BPPARAM
# (IPO2::optimXCMS()'s internal findChromPeaks()) would otherwise get the
# platform default, MulticoreParam, which hits the bug above.
#
# Kept last: in a sandbox that can't open sockets this line errors (see
# tests/testthat/helper-source.R), and the functions above must still be
# defined.
BiocParallel::register(bp_workers())
