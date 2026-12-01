# Installs the packages pinned in renv.lock into the Docker image.
#
# If renv::restore() fails (typically a pinned Bioconductor version that is
# no longer served): install the core Bioconductor packages, and IPO2 from
# gitlab.com/CarlBrunius/IPO2, at whatever version is available; retry
# restore(), since one failure can abort before later packages; then install
# anything from the lockfile that is still missing. Actual versions are
# recorded in each run's run_info file.
#
# The package list is read once, first: renv::snapshot() rewrites renv.lock
# to match what is installed, so a later re-read would hide a missing
# package (this once silently dropped writexl).

original_locked_pkgs <- names(renv::lockfile_read("renv.lock")$Packages)

try_restore <- function() {
  tryCatch(
    {
      renv::restore()
      TRUE
    },
    error = function(e) {
      message("renv::restore() failed: ", conditionMessage(e))
      FALSE
    }
  )
}

restore_ok <- try_restore()

if (!restore_ok) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }

  core_bioc_pkgs <- c("BiocParallel", "mzR", "MSnbase", "xcms", "IPO")
  missing_bioc <- intersect(core_bioc_pkgs, setdiff(original_locked_pkgs, rownames(installed.packages())))
  if (length(missing_bioc) > 0) {
    message(sprintf("Installing current devel versions of: %s", paste(missing_bioc, collapse = ", ")))
    BiocManager::install(missing_bioc, update = TRUE, ask = FALSE)
  }

  if ("IPO2" %in% original_locked_pkgs && !"IPO2" %in% rownames(installed.packages())) {
    # IPO2 calls nloptr::nloptr() without declaring it.
    renv::install("nloptr")
    renv::install("gitlab::CarlBrunius/IPO2")
  }

  try_restore()
}

# Final check against the original package list.
missing_pkgs <- setdiff(original_locked_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  message(sprintf("Still missing after restore/fallback: %s", paste(missing_pkgs, collapse = ", ")))
  renv::install(missing_pkgs)
}

# Snapshot once, at the end, so the image's lockfile matches its library.
renv::snapshot(prompt = FALSE)
