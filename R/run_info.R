# Run provenance (code, settings, package versions) and command-line
# arguments.

#' Git commit of the running code: XCMS_PIPELINE_COMMIT (set in the Docker
#' image), else `git describe`, else "unknown".
pipeline_commit <- function() {
  commit <- Sys.getenv("XCMS_PIPELINE_COMMIT", unset = "")
  if (nzchar(commit) && commit != "unknown") {
    return(commit)
  }
  out <- tryCatch(
    suppressWarnings(system2("git", c("describe", "--always", "--dirty"), stdout = TRUE, stderr = FALSE)),
    error = function(e) character(0)
  )
  if (length(out) == 1 && nzchar(out)) out else "unknown"
}

#' Write a run_info file: timestamp, commit, arguments, settings, package
#' versions and sessionInfo().
#'
#' @param args Raw command-line arguments.
#' @param settings Named list of effective settings.
write_run_info <- function(path, args, settings) {
  key_packages <- c("xcms", "MSnbase", "mzR", "IPO2", "IPO", "BiocParallel", "nloptr", "readxl", "writexl")
  versions <- vapply(key_packages, function(p) {
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
  }, character(1))

  lines <- c(
    sprintf("Run started: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("Pipeline commit: %s", pipeline_commit()),
    sprintf("R: %s", R.version.string),
    sprintf("Command-line arguments: %s", paste(args, collapse = " ")),
    "",
    "Effective settings:",
    sprintf("  %s = %s", names(settings), vapply(settings, function(v) paste(format(v), collapse = ", "), character(1))),
    "",
    "Key package versions:",
    sprintf("  %s %s", key_packages, versions),
    "",
    "sessionInfo():",
    utils::capture.output(utils::sessionInfo())
  )
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path)
  invisible(path)
}

#' Read `key=value` arguments over `defaults`; each default's type sets how
#' its value is read. Unknown keys and invalid values stop the run.
#'
#' @param args e.g. c("alignment=obiwarp", "fresh=true").
#' @param defaults Named list of default values.
#' @param choices Named list of allowed values per character setting.
#' @return `defaults` with the given values.
parse_named_args <- function(args, defaults, choices = list()) {
  usage <- paste(sprintf("%s=%s", names(defaults), vapply(defaults, format, "")), collapse = " ")
  for (arg in args) {
    key <- sub("=.*", "", arg)
    if (!grepl("=", arg) || !key %in% names(defaults)) {
      stop(sprintf("Unknown argument '%s'. Arguments (defaults shown): %s", arg, usage), call. = FALSE)
    }
    raw <- sub("^[^=]*=", "", arg)
    value <- switch(typeof(defaults[[key]]),
      integer = suppressWarnings(as.integer(raw)),
      logical = as.logical(toupper(raw)),
      tolower(raw)
    )
    allowed <- choices[[key]]
    if (is.na(value) || (!is.null(allowed) && !value %in% allowed)) {
      stop(sprintf(
        "Invalid value in '%s'%s.", arg,
        if (is.null(allowed)) "" else sprintf(" (one of: %s)", paste(allowed, collapse = ", "))
      ), call. = FALSE)
    }
    defaults[[key]] <- value
  }
  defaults
}
