# Stata 19 Base Reference Manual — log
# https://www.stata.com/manuals/rlog.pdf
#
#   log using myfile
#   quietly log using myfile
#   log close

test_that("log: manual example output", {
  res <- run_manual_example(
    c(
      "log using myfile",
      "quietly log using myfile",
      "log close"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "name:\\s+<unnamed>")
  expect_manual_output_match(res, "log:\\s+.*myfile\\.smcl")
  expect_manual_output_match(res, "log type:\\s+smcl")
  expect_true(file.exists(file.path(res$workdir, "myfile.smcl")))
  expect_gt(file.info(file.path(res$workdir, "myfile.smcl"))$size, 0)
})

