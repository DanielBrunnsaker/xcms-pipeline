test_that("get_included defaults to TRUE when the column is missing", {
  sheet <- data.frame(x = 1:3)
  expect_equal(get_included(sheet), c(TRUE, TRUE, TRUE))
})

test_that("get_included treats NA as TRUE (opt-out, not opt-in)", {
  sheet <- data.frame(include = c(TRUE, FALSE, NA))
  expect_equal(get_included(sheet), c(TRUE, FALSE, TRUE))
})

test_that("disambiguate_sample_names leaves unique names alone, always batch-qualified", {
  parsed <- data.frame(
    batch = c("B1", "B1"),
    sample_name = c("Sample1", "Sample2"),
    plate = NA_character_,
    injection_order = c(1, 2),
    stringsAsFactors = FALSE
  )
  result <- disambiguate_sample_names(parsed)
  expect_equal(result$sample_label, c("B1-Sample1", "B1-Sample2"))
})

test_that("disambiguate_sample_names batch-qualifies the SAME sample_name repeated across batches", {
  # The normal multi-batch case: one "sQC03" per batch, every batch --
  # must never collide, since sample_label becomes feature_table.csv's
  # column names.
  parsed <- data.frame(
    batch = c("B1", "B2", "B3"),
    sample_name = c("sQC03", "sQC03", "sQC03"),
    plate = NA_character_,
    injection_order = c(1, 50, 99),
    stringsAsFactors = FALSE
  )
  result <- disambiguate_sample_names(parsed)
  expect_equal(result$sample_label, c("B1-sQC03", "B2-sQC03", "B3-sQC03"))
  expect_equal(length(unique(result$sample_label)), 3)
})

test_that("disambiguate_sample_names labels duplicates by chronological plate order", {
  parsed <- data.frame(
    batch = c("B1", "B1", "B1"),
    sample_name = c("sQC01", "sQC01", "sQC01"),
    plate = NA_character_,
    injection_order = c(30, 10, 20),
    stringsAsFactors = FALSE
  )
  result <- disambiguate_sample_names(parsed)
  # Row 2 (injection_order 10) is chronologically first -> Plate1, row 3
  # (order 20) second -> Plate2, row 1 (order 30) third -> Plate3.
  expect_equal(result$sample_label[2], "B1-Plate1-sQC01")
  expect_equal(result$sample_label[3], "B1-Plate2-sQC01")
  expect_equal(result$sample_label[1], "B1-Plate3-sQC01")
})

test_that("disambiguate_sample_names uses a real plate over a synthetic one", {
  parsed <- data.frame(
    batch = c("B1", "B1"),
    sample_name = c("sQC01", "sQC01"),
    plate = c("Plate9", NA),
    injection_order = c(1, 2),
    stringsAsFactors = FALSE
  )
  result <- disambiguate_sample_names(parsed)
  expect_equal(result$sample_label[1], "B1-Plate9-sQC01")
})

test_that("disambiguate_sample_names falls back to injection_order when a real plate value repeats", {
  # Both rows record the SAME real plate for the same batch/sample_name --
  # (2)'s plate-insertion doesn't separate them (it trusts a real plate
  # value as-is), so (3) must break the tie via injection_order instead.
  parsed <- data.frame(
    batch = c("B1", "B1"),
    sample_name = c("sQC01", "sQC01"),
    plate = c("P1", "P1"),
    injection_order = c(5, 7),
    stringsAsFactors = FALSE
  )
  result <- disambiguate_sample_names(parsed)
  expect_equal(result$sample_label, c("B1-P1-sQC01-run5", "B1-P1-sQC01-run7"))
  expect_equal(length(unique(result$sample_label)), 2)
})

test_that("disambiguate_sample_names guarantees uniqueness even with fully identical metadata", {
  # Pathological case: same batch, same real plate, same sample_name, AND
  # the same injection_order -- (1)-(3) all collapse to the same string,
  # so (4)'s make.unique() backstop is the only thing left to guarantee
  # uniqueness.
  parsed <- data.frame(
    batch = c("B1", "B1"),
    sample_name = c("sQC01", "sQC01"),
    plate = c("P1", "P1"),
    injection_order = c(5, 5),
    stringsAsFactors = FALSE
  )
  result <- disambiguate_sample_names(parsed)
  expect_equal(length(unique(result$sample_label)), 2)
  expect_equal(result$sample_label[1], "B1-P1-sQC01-run5")
  expect_true(grepl("^B1-P1-sQC01-run5-dup", result$sample_label[2]))
})

test_that("build_sample_sheet defaults include to FALSE for needs_review rows, TRUE otherwise", {
  parsed <- data.frame(
    filepath = c("f1.mzML", "f2.mzML"), filename = c("f1.mzML", "f2.mzML"),
    date = as.Date(c("2024-01-01", "2024-01-02")),
    batch = c("B1", NA), plate = NA_character_,
    column = c("RP", NA), polarity = c("POS", NA),
    sample_name = c("s1", NA), sample_type = c("Sample", NA),
    is_qc = c(FALSE, NA), injection_order = c(1L, NA),
    injection_order_source = "filename", spectrum_mode = NA_character_,
    needs_review = c(FALSE, TRUE), parse_error = c(NA_character_, "bad filename"),
    stringsAsFactors = FALSE
  )
  sheet <- build_sample_sheet(parsed)
  expect_equal(sheet$include[sheet$filename == "f1.mzML"], TRUE)
  expect_equal(sheet$include[sheet$filename == "f2.mzML"], FALSE)
})

test_that("validate_sample_sheet errors on a missing required column", {
  sheet <- data.frame(filepath = character(0))
  expect_error(validate_sample_sheet(sheet), "missing required column")
})

test_that("validate_sample_sheet errors on wrong column types", {
  f <- tempfile(fileext = ".mzML")
  file.create(f)
  on.exit(unlink(f))

  base <- data.frame(
    filepath = f, batch = "B1", column = "RP", polarity = "POS", sample_name = "s1",
    sample_label = "s1", sample_type = "Sample",
    injection_order = 1, stringsAsFactors = FALSE
  )

  bad_injection_order <- base
  bad_injection_order$injection_order <- "1"
  expect_error(validate_sample_sheet(bad_injection_order), "injection_order.*must be numeric")
})

test_that("validate_sample_sheet errors when a referenced file doesn't exist", {
  sheet <- data.frame(
    filepath = "/no/such/file.mzML", batch = "B1", column = "RP", polarity = "POS",
    sample_name = "s1", sample_label = "s1", sample_type = "Sample",
    injection_order = 1, stringsAsFactors = FALSE
  )
  expect_error(validate_sample_sheet(sheet), "doesn.t exist on disk")
})

test_that("validate_sample_sheet passes for a well-formed sheet", {
  f <- tempfile(fileext = ".mzML")
  file.create(f)
  on.exit(unlink(f))

  sheet <- data.frame(
    filepath = f, batch = "B1", column = "RP", polarity = "POS", sample_name = "s1",
    sample_label = "s1", sample_type = "Sample",
    injection_order = 1, stringsAsFactors = FALSE
  )
  expect_true(validate_sample_sheet(sheet))
})

test_that("validate_sample_sheet checks included rows only: blanks, sample_type, missing files", {
  f <- tempfile(fileext = ".mzML")
  file.create(f)
  on.exit(unlink(f))
  sheet <- data.frame(
    filepath = c(f, "/deleted.mzML"), batch = c("B1", NA), column = "RP", polarity = "POS",
    sample_name = "s1", sample_label = c("s1", "s2"), sample_type = c("Sample", "QC"),
    injection_order = 1:2, include = c(TRUE, FALSE), stringsAsFactors = FALSE
  )
  # The bad row is excluded: blank batch, unknown type and missing file are all fine.
  expect_true(validate_sample_sheet(sheet))

  sheet$include <- TRUE
  expect_error(validate_sample_sheet(sheet), "blank required field")
  sheet$batch <- "B1"
  expect_error(validate_sample_sheet(sheet), "sample_type other than")
  sheet$sample_type <- "Sample"
  expect_error(validate_sample_sheet(sheet), "doesn't exist on disk")
})

test_that("validate_sample_sheet errors on a duplicate sample_label within one column/polarity group", {
  fs <- replicate(2, tempfile(fileext = ".mzML"))
  file.create(fs)
  on.exit(unlink(fs))

  sheet <- data.frame(
    filepath = fs, batch = "B1", column = "RP", polarity = "POS", sample_name = c("s1", "s2"),
    sample_label = c("dup", "dup"), sample_type = "Sample",
    injection_order = c(1, 2), stringsAsFactors = FALSE
  )
  expect_error(validate_sample_sheet(sheet), "duplicate sample_label")
})

test_that("validate_sample_sheet allows the same sample_label in different column/polarity groups", {
  fs <- replicate(2, tempfile(fileext = ".mzML"))
  file.create(fs)
  on.exit(unlink(fs))

  sheet <- data.frame(
    filepath = fs, batch = "B1", column = "RP", polarity = c("POS", "NEG"), sample_name = c("s1", "s1"),
    sample_label = c("same", "same"), sample_type = "Sample",
    injection_order = c(1, 2), stringsAsFactors = FALSE
  )
  expect_true(validate_sample_sheet(sheet))
})

test_that("validate_sample_sheet ignores duplicate sample_label among excluded rows", {
  fs <- replicate(2, tempfile(fileext = ".mzML"))
  file.create(fs)
  on.exit(unlink(fs))

  sheet <- data.frame(
    filepath = fs, batch = "B1", column = "RP", polarity = "POS", sample_name = c("s1", "s2"),
    sample_label = c("dup", "dup"), sample_type = "Sample",
    injection_order = c(1, 2), include = c(TRUE, FALSE), stringsAsFactors = FALSE
  )
  expect_true(validate_sample_sheet(sheet))
})

test_that("read_sample_sheet keeps text that only appears after row 1000", {
  skip_if_not_installed("openxlsx")
  path <- tempfile(fileext = ".xlsx")
  df <- data.frame(
    filepath = sprintf("/data/f%04d.mzML", 1:1500),
    plate = c(rep(NA, 1200), rep("Plate2", 300)),
    stringsAsFactors = FALSE
  )
  openxlsx::write.xlsx(df, path)
  back <- read_sample_sheet(path)
  expect_type(back$plate, "character")
  expect_equal(sum(back$plate == "Plate2", na.rm = TRUE), 300)
})

test_that("build_sample_sheet orders by injection_order, not batch name as text", {
  parsed <- data.frame(
    filepath = c("a", "b", "c"), filename = c("a", "b", "c"),
    needs_review = FALSE, parse_error = NA_character_, date = as.Date("2024-01-01"),
    batch = c("B10W30", "B2W12", "B9W20"), plate = NA_character_,
    column = "RP", polarity = "POS", sample_name = c("s1", "s2", "s3"),
    sample_type = "Sample", is_qc = FALSE, injection_order = c(3L, 1L, 2L),
    injection_order_source = "acquisition_time", spectrum_mode = NA_character_,
    stringsAsFactors = FALSE
  )
  sheet <- build_sample_sheet(parsed)
  expect_equal(sheet$batch, c("B2W12", "B9W20", "B10W30"))
})

test_that("build_sample_sheet adds batch_plate: batch_plate, or batch when there's no plate", {
  parsed <- data.frame(
    filepath = c("a", "b", "c"), filename = c("a", "b", "c"),
    needs_review = c(FALSE, FALSE, TRUE), parse_error = NA_character_, date = as.Date("2024-01-01"),
    batch = c("B5W17", "B5W17", NA), plate = c("Plate2", NA, NA),
    column = "RP", polarity = "POS", sample_name = c("s1", "s2", NA),
    sample_type = "Sample", is_qc = FALSE, injection_order = 1:3,
    injection_order_source = "acquisition_time", spectrum_mode = NA_character_,
    stringsAsFactors = FALSE
  )
  sheet <- build_sample_sheet(parsed)
  expect_equal(sheet$batch_plate, c("B5W17_Plate2", "B5W17", NA))
})
