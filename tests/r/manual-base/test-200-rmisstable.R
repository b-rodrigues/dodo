# Stata 19 Base Reference Manual — misstable
# https://www.stata.com/manuals/rmisstable.pdf
#
#   misstable summarize
#   quietly misstable summarize, generate(miss_)
#   describe miss_*

test_that("misstable: manual example output", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable summarize",
      "quietly misstable summarize, generate(miss_)",
      "describe miss_*"
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "age\\s+3\\s+122\\s+5\\s+17\\s+21")
  expect_manual_output_match(res, "female\\s+3\\s+122\\s+2\\s+0\\s+1")
  expect_manual_output_match(res, "dept\\s+9\\s+116\\s+4\\s+1\\s+4")
  expect_manual_output_match(res, "miss_age\\s+byte\\s+%8\\.0g\\s+\\(age>=.\\)")
  expect_manual_output_match(res, "miss_female\\s+byte\\s+%8\\.0g\\s+\\(female>=.\\)")
  expect_manual_output_match(res, "miss_dept\\s+byte\\s+%8\\.0g\\s+\\(dept>=.\\)")
})

