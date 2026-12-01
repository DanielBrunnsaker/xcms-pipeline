make_sheet <- function(types, batches, counts = NULL) {
  data.frame(
    filepath = sprintf("/data/f%02d.mzML", seq_along(types)),
    sample_label = sprintf("f%02d", seq_along(types)),
    injection_order = seq_along(types),
    sample_type = types, batch = batches,
    stringsAsFactors = FALSE
  )
}

test_that("an all-healthy batch loses nothing", {
  sheet <- make_sheet(c(rep("Sample", 8), "sQC", "sQC"), "B1")
  counts <- c(900, 1000, 1100, 950, 1050, 980, 1020, 1000, 1010, 990)
  result <- check_injections(sheet, counts)
  expect_true(all(result$status == "passed"))
})

test_that("a missed injection fails, with its ratio to the batch reference", {
  sheet <- make_sheet(rep("Sample", 8), "B1")
  counts <- c(1000, 1000, 1000, 1000, 1000, 1000, 1000, 100)
  result <- check_injections(sheet, counts)
  expect_equal(result$status, c(rep("passed", 7), "failed"))
  expect_equal(result$batch_reference[1], 1000)
  expect_equal(result$ratio[8], 0.1)
  expect_match(result$reason[8], "failed injection")
})

test_that("a batch where every sQC failed is caught against its samples", {
  sheet <- make_sheet(c(rep("Sample", 6), "sQC", "sQC", "sQC"), "B1")
  counts <- c(rep(1000, 6), 50, 80, 60)
  result <- check_injections(sheet, counts)
  expect_true(all(result$status[7:9] == "failed"))
  expect_true(all(result$status[1:6] == "passed"))
})

test_that("ltQC is checked against the reference but doesn't contribute to it", {
  sheet <- make_sheet(c(rep("Sample", 4), "ltQC", "ltQC", "ltQC", "ltQC"), "B1")
  # Huge healthy ltQCs would drag the reference up if they counted.
  counts <- c(1000, 1000, 1000, 1000, 100000, 100000, 100000, 100)
  result <- check_injections(sheet, counts)
  expect_equal(result$batch_reference[1], 1000)
  expect_equal(result$status[5:8], c("passed", "passed", "passed", "failed"))
})

test_that("blanks are not checked", {
  sheet <- make_sheet(c(rep("Sample", 4), "Blank"), "B1")
  result <- check_injections(sheet, c(1000, 1000, 1000, 1000, 1))
  expect_equal(result$status[5], "not checked")
})

test_that("each batch is judged against its own reference", {
  sheet <- make_sheet(rep("Sample", 8), rep(c("B1", "B2"), each = 4))
  # B2 sits 10x lower overall but is internally consistent: nothing fails.
  counts <- c(rep(1000, 4), rep(100, 4))
  result <- check_injections(sheet, counts)
  expect_true(all(result$status == "passed"))
})

test_that("a batch with too few Sample/sQC files is not evaluated", {
  sheet <- make_sheet(c("Sample", "Sample", "ltQC", rep("Sample", 3)), c("B1", "B1", "B1", "B2", "B2", "B2"))
  result <- check_injections(sheet, c(1000, 1000, 10, 1000, 1000, 1000))
  expect_equal(result$status[1:3], rep("not evaluated", 3))
  expect_match(result$reason[3], "2 Sample/sQC")
  expect_true(all(result$status[4:6] == "passed"))
})

test_that("injection_sensitivity counts failures per threshold, also on a subset", {
  sheet <- make_sheet(rep("Sample", 8), "B1")
  # Ratios 0.1 and 0.28: the second fails at 30%/35% but not at 25%.
  counts <- c(rep(1000, 6), 100, 280)
  result <- check_injections(sheet, counts)
  sens <- injection_sensitivity(result)
  expect_equal(sens$n_failed[sens$threshold == 0.25], 1)
  expect_equal(sens$n_failed[sens$threshold == 0.30], 2)
  expect_equal(injection_sensitivity(result[7, ])$n_failed[sens$threshold == 0.25], 1)
})

test_that("report_injection_check warns when the count depends on the threshold", {
  sheet <- make_sheet(rep("Sample", 8), "B1")
  result <- check_injections(sheet, c(rep(1000, 6), 100, 280))
  msgs <- testthat::capture_messages(report_injection_check(result[5:8, ], "RP_POS"))
  expect_true(any(grepl("changes with the threshold", msgs)))
  clean <- check_injections(sheet, c(rep(1000, 7), 50))
  msgs <- testthat::capture_messages(report_injection_check(clean, "RP_POS"))
  expect_false(any(grepl("changes with the threshold", msgs)))
})

test_that("batches_without_qc lists batches whose QCs all failed", {
  sheet <- make_sheet(
    c(rep("Sample", 4), "sQC", "sQC", rep("Sample", 4), "sQC", "sQC"),
    rep(c("B1", "B2"), each = 6)
  )
  counts <- c(rep(1000, 4), 50, 50, rep(1000, 4), 1000, 50)
  no_qc <- batches_without_qc(check_injections(sheet, counts))
  expect_equal(no_qc$batch, "B1")
  expect_equal(no_qc$sample_type, "sQC")
})

test_that("select_reference_samples spreads up to n samples per batch", {
  sheet <- make_sheet(c(rep("Sample", 20), "sQC", rep("Sample", 3)), c(rep("B1", 21), rep("B2", 3)))
  picked <- select_reference_samples(sheet, n_per_batch = 5)
  expect_equal(sum(picked$batch == "B1"), 5)
  expect_equal(sum(picked$batch == "B2"), 3)
  expect_true(all(picked$sample_type == "Sample"))
  b1 <- picked$injection_order[picked$batch == "B1"]
  expect_equal(range(b1), c(1, 20))
})
