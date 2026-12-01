make_sheet <- function(n, sample_type = "sQC", batch = "B1", injection_order = seq_len(n),
                       filepath = paste0("f", seq_len(n)), spectrum_mode = NA_character_,
                       qc_flagged = FALSE) {
  data.frame(
    filepath = filepath, sample_type = sample_type, batch = batch,
    injection_order = injection_order, spectrum_mode = spectrum_mode,
    qc_flagged = qc_flagged, column = "RP", polarity = "POS",
    stringsAsFactors = FALSE
  )
}

test_that("select_ipo_subset prefers sQC when there are enough", {
  sheet <- rbind(
    make_sheet(3, "sQC", filepath = paste0("qc", 1:3)),
    make_sheet(5, "Sample", filepath = paste0("s", 1:5), injection_order = 1:5)
  )
  result <- select_ipo_subset(sheet, n = 3, min_qc = 2)
  expect_true(all(grepl("^qc", result)))
})

test_that("select_ipo_subset falls through to ltQC when sQC is insufficient", {
  sheet <- rbind(
    make_sheet(1, "sQC", filepath = "qc1"),
    make_sheet(3, "ltQC", filepath = paste0("lt", 1:3))
  )
  result <- select_ipo_subset(sheet, n = 3, min_qc = 2)
  expect_true(all(grepl("^lt", result)))
})

test_that("select_ipo_subset returns NULL rather than tuning on study samples", {
  sheet <- rbind(
    make_sheet(1, "sQC", filepath = "qc1"),
    make_sheet(1, "ltQC", filepath = "lt1"),
    make_sheet(4, "Sample", filepath = paste0("s", 1:4), injection_order = 1:4)
  )
  expect_null(select_ipo_subset(sheet, n = 4, min_qc = 2))
})

test_that("select_ipo_subset excludes qc_flagged rows before counting toward min_qc", {
  sheet <- rbind(
    make_sheet(3, "sQC", filepath = paste0("qc", 1:3), qc_flagged = c(TRUE, TRUE, FALSE)),
    make_sheet(3, "ltQC", filepath = paste0("lt", 1:3))
  )
  # Only 1 unflagged sQC remains (< min_qc = 2) -> falls through to ltQC.
  result <- select_ipo_subset(sheet, n = 3, min_qc = 2)
  expect_true(all(grepl("^lt", result)))
})

test_that("select_ipo_subset spreads a single batch evenly across injection_order", {
  sheet <- make_sheet(10, "sQC", injection_order = 1:10, filepath = paste0("f", 1:10))
  result <- select_ipo_subset(sheet, n = 4, min_qc = 2)
  expect_equal(result, c("f1", "f4", "f7", "f10"))
})

test_that("select_ipo_subset subsamples batches evenly when there are more than n", {
  sheet <- do.call(rbind, lapply(1:6, function(i) {
    make_sheet(1, "sQC", batch = paste0("B", i), injection_order = i, filepath = paste0("fB", i))
  }))
  result <- select_ipo_subset(sheet, n = 4, min_qc = 2)
  expect_equal(sort(unname(result)), sort(c("fB1", "fB3", "fB4", "fB6")))
})

test_that("select_ipo_subset distributes n evenly across fewer/equal batches", {
  b1 <- make_sheet(4, "sQC", batch = "B1", injection_order = 1:4, filepath = paste0("fB1_", 1:4))
  b2 <- make_sheet(4, "sQC", batch = "B2", injection_order = 5:8, filepath = paste0("fB2_", 1:4))
  sheet <- rbind(b1, b2)
  result <- select_ipo_subset(sheet, n = 4, min_qc = 2)
  expect_equal(sort(result), sort(c("fB1_1", "fB1_4", "fB2_1", "fB2_4")))
})

test_that("select_ipo_subset gives any remainder to the earliest batches", {
  b1 <- make_sheet(1, "sQC", batch = "B1", injection_order = 1, filepath = "fB1_1")
  b2 <- make_sheet(1, "sQC", batch = "B2", injection_order = 2, filepath = "fB2_1")
  b3 <- make_sheet(1, "sQC", batch = "B3", injection_order = 3, filepath = "fB3_1")
  sheet <- rbind(b1, b2, b3)
  # n=4 across 3 batches -> per_batch_n = c(2,1,1), but each batch only has
  # 1 file available, so pick_spread just caps at what's there either way.
  result <- select_ipo_subset(sheet, n = 4, min_qc = 2)
  expect_equal(sort(result), c("fB1_1", "fB2_1", "fB3_1"))
})

test_that("select_ipo_subset prefers a uniform spectrum mode when one has enough candidates", {
  sheet <- make_sheet(
    5, "sQC", injection_order = 1:5, filepath = paste0("f", 1:5),
    spectrum_mode = c("centroid", "centroid", "centroid", "centroid", "profile")
  )
  result <- select_ipo_subset(sheet, n = 4, min_qc = 2)
  expect_equal(sort(result), c("f1", "f2", "f3", "f4"))
})

test_that("select_ipo_subset ignores flagged QCs and a missing qc_flagged column", {
  expect_null(select_ipo_subset(make_sheet(2, "sQC", qc_flagged = c(FALSE, TRUE)), n = 4, min_qc = 2))
  sheet <- make_sheet(2, "sQC")
  sheet$qc_flagged <- NULL
  expect_length(select_ipo_subset(sheet, n = 4, min_qc = 2), 2)
})

test_that("pick_peaks_cached calls pick_fn and writes a cache on a miss", {
  cache_path <- tempfile()
  on.exit(unlink(cache_path))
  calls <- 0
  stub_pick <- function(filepaths, centwave_param, spectrum_modes) {
    calls <<- calls + 1
    "picked-result"
  }
  result <- pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  expect_equal(result, "picked-result")
  expect_equal(calls, 1)
  expect_true(file.exists(cache_path))
  expect_false(file.exists(paste0(cache_path, ".tmp")))
})

test_that("pick_peaks_cached reuses the cache when files/params match exactly", {
  cache_path <- tempfile()
  on.exit(unlink(cache_path))
  calls <- 0
  stub_pick <- function(filepaths, centwave_param, spectrum_modes) {
    calls <<- calls + 1
    "picked-result"
  }
  pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  result <- pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  expect_equal(result, "picked-result")
  expect_equal(calls, 1) # second call was a cache hit, pick_fn not called again
})

test_that("pick_peaks_cached recomputes when centwave_param differs from the cache", {
  cache_path <- tempfile()
  on.exit(unlink(cache_path))
  calls <- 0
  stub_pick <- function(filepaths, centwave_param, spectrum_modes) {
    calls <<- calls + 1
    sprintf("picked-%d", centwave_param$ppm)
  }
  pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  result <- pick_peaks_cached(c("a", "b"), list(ppm = 10), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  expect_equal(result, "picked-10")
  expect_equal(calls, 2)
})

test_that("pick_peaks_cached recomputes when filepaths differ from the cache", {
  cache_path <- tempfile()
  on.exit(unlink(cache_path))
  calls <- 0
  stub_pick <- function(filepaths, centwave_param, spectrum_modes) {
    calls <<- calls + 1
    "picked-result"
  }
  pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  pick_peaks_cached(c("a", "c"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  expect_equal(calls, 2)
})

test_that("pick_peaks_cached ignores a corrupt cache file and recomputes", {
  cache_path <- tempfile()
  on.exit(unlink(cache_path))
  writeLines("not a valid rds file", cache_path)
  calls <- 0
  stub_pick <- function(filepaths, centwave_param, spectrum_modes) {
    calls <<- calls + 1
    "picked-result"
  }
  result <- pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  expect_equal(result, "picked-result")
  expect_equal(calls, 1)
})

test_that("pick_peaks_cached with fresh = TRUE ignores and overwrites an existing cache", {
  cache_path <- tempfile()
  on.exit(unlink(cache_path))
  calls <- 0
  stub_pick <- function(filepaths, centwave_param, spectrum_modes) {
    calls <<- calls + 1
    "picked-result"
  }
  pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, pick_fn = stub_pick
  )
  pick_peaks_cached(c("a", "b"), list(ppm = 5), c("centroid", "centroid"),
    cache_path = cache_path, fresh = TRUE, pick_fn = stub_pick
  )
  expect_equal(calls, 2)
})

test_that("select_center_sample picks the non-flagged sQC closest to the median injection_order", {
  types <- c("sQC", "sQC", "sQC", "ltQC")
  order <- c(1, 5, 10, 3)
  # median(c(1,5,10,3)) == 4 -- order 5 (idx 2) is closer to 4 than 1 or 10.
  result <- select_center_sample(types, order)
  expect_equal(result$idx, 2)
  expect_equal(result$type, "sQC")
})

test_that("select_center_sample falls back to ltQC when no non-flagged sQC is available", {
  types <- c("sQC", "ltQC", "ltQC")
  flagged <- c(TRUE, FALSE, FALSE)
  order <- c(5, 1, 8)
  # median(c(5,1,8)) == 5 -- order 8 (idx 3) is closer to 5 than order 1 is.
  result <- select_center_sample(types, order, qc_flagged = flagged)
  expect_equal(result$idx, 3)
  expect_equal(result$type, "ltQC")
})

test_that("select_center_sample returns NULL when neither tier has any file", {
  types <- c("Sample", "Sample", "Blank")
  order <- c(1, 2, 3)
  result <- select_center_sample(types, order)
  expect_null(result)
})

test_that("select_center_sample excludes qc_flagged rows before picking", {
  types <- c("sQC", "sQC")
  flagged <- c(TRUE, FALSE)
  order <- c(1, 2)
  result <- select_center_sample(types, order, qc_flagged = flagged)
  expect_equal(result$idx, 2)
})

test_that("select_center_sample uses the WHOLE group's median injection_order, not just the candidate pool's", {
  types <- c("sQC", "sQC", "Sample", "Sample", "Sample")
  order <- c(1, 2, 10, 11, 12)
  # Whole-group median(c(1,2,10,11,12)) == 10 -- sQC idx 2 (order 2) is
  # closer to 10 than idx 1 (order 1). A candidate-only median (median of
  # just the two sQC values, 1.5) would wrongly prefer idx 1 instead.
  result <- select_center_sample(types, order)
  expect_equal(result$idx, 2)
})

test_that("select_center_sample treats a missing qc_flagged as nothing flagged", {
  types <- rep("sQC", 2)
  order <- c(1, 2)
  expect_no_error(result <- select_center_sample(types, order))
  expect_true(result$idx %in% c(1, 2))
})

test_that("keyed cache: reuses on matching key, recomputes on changed key", {
  dir <- tempfile()
  value_path <- file.path(dir, "v.rds")
  key_path <- file.path(dir, "v_key.rds")
  write_keyed_cache("value1", value_path, key_path, list(files = c("a", "b")))

  expect_equal(read_keyed_cache(value_path, key_path, list(files = c("a", "b")), "x"), "value1")
  expect_null(read_keyed_cache(value_path, key_path, list(files = c("a", "c")), "x"))
  expect_equal(readRDS(value_path), "value1")
})

test_that("keyed cache: a legacy value with no key file is still reused", {
  dir <- tempfile()
  dir.create(dir)
  value_path <- file.path(dir, "v.rds")
  saveRDS("legacy", value_path)
  expect_message(
    expect_equal(read_keyed_cache(value_path, file.path(dir, "k.rds"), list(1), "x"), "legacy"),
    "before cache keys existed"
  )
})

test_that("keyed cache: missing files return NULL", {
  dir <- tempfile()
  expect_null(read_keyed_cache(file.path(dir, "v.rds"), file.path(dir, "k.rds"), list(1), "x"))
})

test_that("flag_alignment_shifts flags only a shift far beyond its batch", {
  log <- data.frame(
    file = sprintf("f%d", 1:9),
    status = c("reference", rep("aligned", 7), "excluded"),
    max_shift_s = c(0, 10, 12, 11, 9, 13, 10, 80, NA),
    stringsAsFactors = FALSE
  )
  out <- flag_alignment_shifts(log)
  expect_equal(which(out$shift_flagged), 8)
  expect_false(out$shift_flagged[1]) # reference
  expect_false(out$shift_flagged[9]) # excluded
})

test_that("flag_alignment_shifts uses each batch's own reference", {
  log <- data.frame(
    status = "aligned",
    max_shift_s = c(5, 6, 5, 6, 50, 60, 55, 58),
    stringsAsFactors = FALSE
  )
  # B2 shifts are 10x B1's but consistent within B2: nothing flagged.
  out <- flag_alignment_shifts(log, batches = rep(c("B1", "B2"), each = 4))
  expect_false(any(out$shift_flagged))
})

test_that("flag_alignment_shifts leaves tiny batches unevaluated", {
  log <- data.frame(status = "aligned", max_shift_s = c(1, 100), stringsAsFactors = FALSE)
  out <- flag_alignment_shifts(log)
  expect_true(all(is.na(out$shift_reference_s)))
  expect_false(any(out$shift_flagged))
})

test_that("build_feature_table adds a Blank count (blank files with a detected peak) only when there are blanks", {
  skip_if_not_installed("xcms")
  defs <- data.frame(mzmed = c(100, 200), npeaks = c(4, 2), Sample = c(1, 1), sQC = c(1, 1), row.names = c("FT1", "FT2"))
  defs$peakidx <- list(1:4, 5:6)
  # Files: Sample, Blank, sQC, Blank. NA in `detected` = gap-filled.
  all_values <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), nrow = 2)
  detected <- all_values
  detected[2, c(2, 4)] <- NA
  local_mocked_bindings(
    featureDefinitions = function(object, ...) defs,
    featureValues = function(object, value = "into", filled = TRUE, ...) if (filled) all_values else detected,
    .package = "xcms"
  )

  ft <- build_feature_table(NULL, c("S1", "B1", "Q1", "B2"), c("Sample", "Blank", "sQC", "Blank"))
  expect_equal(ft$Blank, c(2, 0))
  expect_equal(ft$n_filled, c(0, 2))
  expect_equal(names(ft)[1:5], c("feature", "mzmed", "npeaks", "Sample", "sQC"))

  no_blanks <- build_feature_table(NULL, c("S1", "S2", "Q1", "S3"), c("Sample", "Sample", "sQC", "Sample"))
  expect_false("Blank" %in% names(no_blanks))
})

test_that("check_alignment_failures allows a few failures but stops on many", {
  files <- sprintf("f%02d.mzML", 1:40)
  reasons <- rep("argument of length 0", 40)
  # 2 of 40 = 5%: still bad files, not a systematic problem.
  expect_silent(check_alignment_failures(seq_len(40) <= 2, reasons, files))
  # One failure is always allowed, even in a small group.
  expect_silent(check_alignment_failures(c(TRUE, FALSE, FALSE), reasons[1:3], files[1:3]))
  # 3 of 40 = 7.5%: stops, naming the first failures.
  expect_error(check_alignment_failures(seq_len(40) <= 3, reasons, files), "3 of 40 files.*f01.mzML: argument of length 0")
})
