test_that("pipeline_commit prefers the baked-in image commit", {
  withr_env <- Sys.getenv("XCMS_PIPELINE_COMMIT", unset = NA)
  on.exit(if (is.na(withr_env)) Sys.unsetenv("XCMS_PIPELINE_COMMIT") else Sys.setenv(XCMS_PIPELINE_COMMIT = withr_env))
  Sys.setenv(XCMS_PIPELINE_COMMIT = "abc1234-dirty")
  expect_equal(pipeline_commit(), "abc1234-dirty")
})

test_that("write_run_info records settings, versions and sessionInfo", {
  path <- tempfile(fileext = ".txt")
  write_run_info(path, c("/data", "global"), list(ipo_scope = "global", injection_check = "exclude"))
  text <- readLines(path)
  expect_true(any(grepl("^Pipeline commit: ", text)))
  expect_true(any(grepl("Command-line arguments: /data global", text, fixed = TRUE)))
  expect_true(any(grepl("ipo_scope = global", text, fixed = TRUE)))
  expect_true(any(grepl("^  xcms ", text)))
  expect_true(any(grepl("sessionInfo", text, fixed = TRUE)))
})
