# Shared BiocParallel backend. SnowParam (sockets), not MulticoreParam
# (fork): MulticoreParam hits a BiocParallel bug here ("wrong args for
# environment subassignment"), and Windows has no fork().

#' Worker count: XCMS_PIPELINE_CORES if set, else detected cores minus
#' `headroom`.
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

#' SnowParam with `workers` workers, capped at default_worker_count().
bp_workers <- function(workers = default_worker_count()) {
  BiocParallel::SnowParam(workers = min(workers, default_worker_count()), progressbar = TRUE)
}

# Session default for calls without BPPARAM (IPO2's internal
# findChromPeaks()). Last, since it errors where sockets are blocked
# (tests/testthat/helper-source.R).
BiocParallel::register(bp_workers())
