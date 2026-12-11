# Peak picking: centWave tuned with IPO2 on a few QC files, then run on
# every file of a group; both cached. The Bioconductor setup is at the
# bottom, so the functions above can be unit-tested without it.

#' Read a cached value if it was computed from the same inputs. A value file
#' without a keyed sidecar (older runs) is reused, with a message.
#'
#' @param value_path,key_path Cached value and its keyed sidecar.
#' @param key Current inputs, compared with `identical()`.
#' @param what Name for messages.
#' @return The cached value, or NULL if missing, unreadable or stale.
read_keyed_cache <- function(value_path, key_path, key, what) {
  if (file.exists(key_path)) {
    stored <- tryCatch(readRDS(key_path), error = function(e) NULL)
    if (!is.null(stored) && identical(stored$key, key)) {
      message(sprintf("Using cached %s: %s", what, value_path))
      return(stored$value)
    }
    message(sprintf(
      "Cached %s at %s was computed from different inputs (files, QC flags, or params changed) -- recomputing.",
      what, value_path
    ))
    return(NULL)
  }

  if (!file.exists(value_path)) {
    return(NULL)
  }
  value <- tryCatch(readRDS(value_path), error = function(e) NULL)
  if (is.null(value)) {
    message(sprintf("Cached %s at %s failed to load -- recomputing.", what, value_path))
    return(NULL)
  }
  message(sprintf(
    "Using cached %s: %s (written before cache keys existed, so it can't be checked against the current sheet/flags -- pass fresh = true to rebuild it).",
    what, value_path
  ))
  value
}

#' Write a value for `read_keyed_cache()`. The keyed sidecar is written
#' first, atomically, so an interrupted write never leaves an unkeyed value.
write_keyed_cache <- function(value, value_path, key_path, key) {
  dir.create(dirname(value_path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- paste0(key_path, ".tmp")
  saveRDS(list(key = key, value = value), tmp_path)
  file.rename(tmp_path, key_path)
  saveRDS(value, value_path)
}

#' QC files for IPO2: non-flagged sQC (ltQC if fewer than `min_qc`), spread
#' across batches and injection order, in one spectrum mode when possible
#' (IPO2 centroids all files or none).
#'
#' @param group_sheet Sample sheet rows for one group.
#' @param n Files to select.
#' @param min_qc Minimum non-flagged files for a QC type to be used.
#' @return File paths, or NULL if neither QC type qualifies.
select_ipo_subset <- function(group_sheet, n = 4, min_qc = 2) {
  prefer_uniform_mode <- function(rows, n) {
    is_profile <- get_spectrum_modes(rows) %in% "profile"
    if (sum(!is_profile) >= n) {
      rows[!is_profile, , drop = FALSE]
    } else if (sum(is_profile) >= n) {
      rows[is_profile, , drop = FALSE]
    } else {
      rows
    }
  }

  pick_spread <- function(rows, k) rows$filepath[spread_indices(nrow(rows), k)]

  pick_representative <- function(rows, n) {
    rows <- rows[order(rows$injection_order), ]
    batches <- unique(rows$batch)

    if (length(batches) <= 1) {
      return(pick_spread(rows, n))
    }

    if (length(batches) > n) {
      # More batches than files: n batches spread over time, middle file of each.
      batches <- batches[spread_indices(length(batches), n)]
      return(vapply(batches, function(b) {
        batch_rows <- rows[rows$batch == b, ]
        mid <- round((nrow(batch_rows) + 1) / 2)
        batch_rows$filepath[mid]
      }, character(1)))
    }

    per_batch_n <- rep(n %/% length(batches), length(batches))
    remainder <- n %% length(batches)
    if (remainder > 0) {
      per_batch_n[seq_len(remainder)] <- per_batch_n[seq_len(remainder)] + 1
    }
    names(per_batch_n) <- batches

    unlist(lapply(batches, function(b) {
      pick_spread(rows[rows$batch == b, ], per_batch_n[[b]])
    }), use.names = FALSE)
  }

  group_sheet <- group_sheet[!qc_flags(group_sheet[["qc_flagged"]], nrow(group_sheet)), , drop = FALSE]

  return_subset <- function(rows, tier_label) {
    picked <- pick_representative(prefer_uniform_mode(rows, n), n)
    if (length(picked) < n) {
      message(sprintf(
        "Only %d %s file(s) available (of %d requested) for column: %s, polarity: %s%s -- optimizing against fewer files than ipo_subset_size.",
        length(picked), tier_label, n, group_sheet$column[1], group_sheet$polarity[1],
        if (length(unique(group_sheet$batch)) == 1) sprintf(", batch: %s", group_sheet$batch[1]) else ""
      ))
    }
    picked
  }

  for (qc_type in c("sQC", "ltQC")) {
    qc_rows <- group_sheet[group_sheet$sample_type == qc_type, , drop = FALSE]
    if (nrow(qc_rows) >= min_qc) {
      return(return_subset(qc_rows, qc_type))
    }
  }
  NULL
}

#' Tune centWave with IPO2 for one group, cached. Starts from the
#' instrument's entry in R/instrument_params.R; without enough non-flagged
#' QCs, uses the starting values as-is (study samples are too heterogeneous
#' to tune on).
#'
#' @param group_sheet Sample sheet rows for this group.
#' @param out_dir Group's output directory.
#' @param ipo_subset_size `n` for `select_ipo_subset()`.
#' @param fresh If TRUE, delete any cached result and checkpoint first.
#' @param min_qc Minimum non-flagged files for a QC type.
#' @return An xcms::CentWaveParam.
run_ipo_optimization <- function(group_sheet, out_dir, ipo_subset_size = 4, fresh = FALSE, min_qc = 2) {
  params_path <- file.path(out_dir, "ipo_params.rds")
  key_path <- file.path(out_dir, "ipo_params_key.rds")
  checkpoint_path <- file.path(out_dir, "ipo_checkpoint.rds")

  if (fresh) {
    if (file.exists(params_path) || file.exists(checkpoint_path)) {
      message("fresh = TRUE: ignoring any cached IPO2 result or checkpoint, re-optimizing from scratch.")
    }
    unlink(c(params_path, key_path, checkpoint_path))
  }

  instrument <- group_instrument(group_sheet)
  instrument_config <- get_instrument_params(
    instrument, group_sheet$column[1], group_sheet$polarity[1]
  )

  search_space <- if (!is.null(instrument_config)) {
    message(sprintf(
      "Using instrument-specific search space for %s / %s / %s",
      instrument, group_sheet$column[1], group_sheet$polarity[1]
    ))
    build_ipo2_search_space(instrument_config)
  } else {
    message("No instrument-specific config found; using generic default search space.")
    default_ipo2_search_space()
  }

  subset_files <- select_ipo_subset(group_sheet, n = ipo_subset_size, min_qc = min_qc)
  qc_available <- !is.null(subset_files)

  cache_key <- list(
    optimized = qc_available,
    subset_files = subset_files,
    search_space = search_space
  )
  cached <- read_keyed_cache(params_path, key_path, cache_key, "IPO2 params")
  if (!is.null(cached)) {
    return(cached)
  }
  unlink(c(params_path, key_path))

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (!qc_available) {
    batches <- unique(group_sheet$batch)
    batch_desc <- if (length(batches) == 1) sprintf("batch: %s, ", batches) else ""
    message(sprintf(
      "No usable QC (sQC or ltQC alone, non-flagged) for IPO optimization (%scolumn: %s, polarity: %s) -- skipping the IPO2 search (won't run it against regular study samples) and using the %s centWave starting point as-is.",
      batch_desc, group_sheet$column[1], group_sheet$polarity[1],
      if (!is.null(instrument_config)) "instrument-specific" else "generic default"
    ))
    centwave_param <- search_space$cwParam
    write_keyed_cache(centwave_param, params_path, key_path, cache_key)
    message(sprintf("Saved (un-optimized) params to: %s", params_path))
    return(centwave_param)
  }

  message(sprintf(
    "Running IPO2 optimization on %d file(s):\n  %s",
    length(subset_files), paste(subset_files, collapse = "\n  ")
  ))

  # Profile-mode subsets are centroided by patched_optimPP() (bottom of file).
  subset_modes <- get_spectrum_modes(group_sheet)[match(subset_files, group_sheet$filepath)]
  n_profile <- sum(subset_modes == "profile", na.rm = TRUE)
  needs_centroiding <- n_profile > 0
  if (needs_centroiding) {
    if (n_profile < length(subset_modes)) {
      warning(
        "IPO subset mixes profile- and centroid-mode files (neither mode ",
        "alone had enough candidates); centroiding the whole subset would ",
        "distort the already-centroid ones.",
        call. = FALSE
      )
    } else {
      message("IPO subset is profile-mode; centroiding it for the search (see patched_optimPP() at the bottom of this file).")
    }
  }
  old_opts <- options(
    xcms_pipeline.centroid_ipo_input = needs_centroiding,
    xcms_pipeline.ipo_checkpoint_path = checkpoint_path,
    xcms_pipeline.ipo_checkpoint_key = cache_key
  )
  on.exit(options(old_opts), add = TRUE)

  # A checkpoint from other inputs isn't comparable; one without a key is kept.
  checkpoint <- if (file.exists(checkpoint_path)) tryCatch(readRDS(checkpoint_path), error = function(e) NULL)
  if (file.exists(checkpoint_path)) {
    stale <- is.null(checkpoint) || ("key" %in% names(checkpoint) && !identical(checkpoint$key, cache_key))
    if (stale) {
      message("Discarding IPO2 checkpoint left by a run with different files/search space.")
      unlink(checkpoint_path)
    } else {
      message(sprintf(
        "Resuming from the checkpoint of an interrupted run (score %.3f). Delete %s to start fresh instead.",
        checkpoint$score, checkpoint_path
      ))
      search_space$cwParam <- checkpoint$cwParam
    }
  }

  optimum <- IPO2::optimXCMS(
    files = subset_files,
    cwParam = search_space$cwParam,
    optimVars = search_space$optimVars,
    upper = search_space$upper,
    lower = search_space$lower,
    algorithm = "NLOPT_LN_NELDERMEAD",
    verbose = TRUE
  )

  centwave_param <- IPO2:::getCentWaveParams(
    par = optimum$solution,
    optimVars = search_space$optimVars,
    customParam = IPO2:::cw2customParam(search_space$cwParam)
  )

  write_keyed_cache(centwave_param, params_path, key_path, cache_key)

  # nloptr only reports the final result, not a per-iteration trace.
  result_summary <- stats::setNames(as.list(optimum$solution), search_space$optimVars)
  result_summary$objective <- -optimum$objective # optimPP() minimizes -score
  result_summary$iterations <- optimum$iterations
  result_summary$status <- optimum$status
  result_summary$message <- optimum$message

  saveRDS(result_summary, file.path(out_dir, "ipo_history.rds"))
  write.csv(as.data.frame(result_summary), file.path(out_dir, "ipo_history.csv"), row.names = FALSE)

  unlink(checkpoint_path)

  message(sprintf("Saved optimized params to: %s", params_path))

  centwave_param
}

#' Read files (centroiding profile-mode ones) and run findChromPeaks().
#'
#' @param spectrum_modes "profile"/"centroid"/NA per file; NULL = all NA.
#' @return An XCMSnExp with peaks picked.
pick_peaks <- function(filepaths, centwave_param, spectrum_modes = NULL) {
  if (is.null(spectrum_modes)) {
    spectrum_modes <- rep(NA_character_, length(filepaths))
  }

  message(sprintf("Reading %d file(s) for peak picking...", length(filepaths)))
  raw_data <- read_raw_data(filepaths, spectrum_modes)

  message("Running findChromPeaks()...")
  xcms::findChromPeaks(raw_data, param = centwave_param, BPPARAM = bp_workers())
}

#' `pick_peaks()` with an on-disk cache, reused only if `filepaths`,
#' `centwave_param` and `spectrum_modes` are identical to the cached ones.
#'
#' @param filepaths,centwave_param,spectrum_modes Passed to `pick_fn()`.
#' @param cache_path Cache file.
#' @param fresh If TRUE, delete any existing cache first.
#' @param pick_fn Called on a cache miss; overridable for tests.
#' @return An XCMSnExp with peaks picked.
pick_peaks_cached <- function(filepaths, centwave_param, spectrum_modes, cache_path,
                               fresh = FALSE, pick_fn = pick_peaks) {
  if (fresh) {
    if (file.exists(cache_path)) {
      message("fresh = TRUE: ignoring cached peak-picking result, recomputing.")
    }
    unlink(cache_path)
  }

  if (file.exists(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) {
      message(sprintf(
        "Cached peak-picking result at %s failed to load (%s) -- recomputing.",
        cache_path, conditionMessage(e)
      ))
      NULL
    })
    if (!is.null(cached) &&
      identical(cached$filepaths, filepaths) &&
      identical(cached$centwave_param, centwave_param) &&
      identical(cached$spectrum_modes, spectrum_modes)) {
      message(sprintf("Using cached peak-picking result: %s", cache_path))
      return(cached$xdata)
    }
    if (!is.null(cached)) {
      message("Cached peak-picking result doesn't match current files/params -- recomputing.")
    }
  }

  xdata <- pick_fn(filepaths, centwave_param, spectrum_modes)

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- paste0(cache_path, ".tmp")
  saveRDS(
    list(filepaths = filepaths, centwave_param = centwave_param, spectrum_modes = spectrum_modes, xdata = xdata),
    tmp_path
  )
  file.rename(tmp_path, cache_path)
  message(sprintf("Cached peak-picking result to: %s", cache_path))

  xdata
}

# --- Bioconductor setup ---
# IPO2 is gitlab.com/CarlBrunius/IPO2 (Nelder-Mead via nloptr), not
# github.com/wmoldham/IPO2. It calls xcms functions unqualified.
library(xcms)

# Patched IPO2 optimPP(): centroids profile-mode input when
# run_ipo_optimization() asks for it (IPO2 reads files without centroiding),
# and checkpoints the best score so an interrupted search can restart from
# it (nloptr can't resume).
patched_optimPP <- function(x0, files, optimVars, customParam, verbose = TRUE) {
  if (verbose) cat("\nParameter values:", x0, "\n")

  cwParam <- getCentWaveParams(par = x0, optimVars = optimVars, customParam = customParam)

  raw_data <- readMSData(files = files, mode = "onDisk")
  if (isTRUE(getOption("xcms_pipeline.centroid_ipo_input", FALSE))) {
    raw_data <- pickPeaks(raw_data)
  }
  xchr <- findChromPeaks(raw_data, param = cwParam)

  xset <- as(xchr, "xcmsSet")
  score <- suppressMessages(IPO2:::calcPPS(xset, "IPO")[5])

  if (verbose) cat("\nIPO score:", score, "\n")

  checkpoint_path <- getOption("xcms_pipeline.ipo_checkpoint_path")
  if (!is.null(checkpoint_path) && is.finite(score)) {
    best_so_far <- if (file.exists(checkpoint_path)) readRDS(checkpoint_path)$score else -Inf
    if (score > best_so_far) {
      saveRDS(
        list(cwParam = cwParam, score = score, key = getOption("xcms_pipeline.ipo_checkpoint_key")),
        checkpoint_path
      )
    }
  }

  -score
}
environment(patched_optimPP) <- asNamespace("IPO2")
assignInNamespace("optimPP", patched_optimPP, ns = "IPO2")
