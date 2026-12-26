# Stata 19 Base Reference Manual — log
# https://www.stata.com/manuals/rlog.pdf
#
#   log using myfile
#   log close
#   quietly log using myfile, replace
#   log close

test_that("log: manual example output", {
  res <- run_manual_example(
    c(
      "log using myfile",
      'display "LOG_HELLO"',
      "log close",
      'display "LOG_STATUS=" r(status)',
      'display "LOG_TYPE=" r(type)',
      "quietly log using myfile, replace",
      'display "LOG_QUIET"',
      "quietly log close"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "name:\\s+<unnamed>")
  expect_manual_output_match(res, "log:\\s+.*myfile\\.smcl")
  expect_manual_output_match(res, "log type:\\s+smcl")
  expect_manual_output_match(res, "opened on:")
  expect_manual_output_match(res, "closed on:")
  expect_identical(manual_tag(res, "LOG_STATUS"), "off")
  expect_identical(manual_tag(res, "LOG_TYPE"), "smcl")
  log_path <- file.path(res$workdir, "myfile.smcl")
  expect_true(file.exists(log_path))
  expect_gt(file.info(log_path)$size, 0)
  log_text <- paste(readLines(log_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("LOG_QUIET", log_text, fixed = TRUE))
})
