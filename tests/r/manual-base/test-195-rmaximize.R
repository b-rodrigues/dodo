# Stata 19 Base Reference Manual — maximize (maximization options for ml)
# https://www.stata.com/manuals/rmaximize.pdf
#
# Manual example from [R] ml Example 1, exercising ml maximize:
#   use auto.dta
#   ml model lf myprobit (foreign = mpg weight)
#   ml maximize

test_that("maximize: manual ml Example 1 probit fit", {
  res <- run_manual_example(
    c(
      "program define myprobit",
      "  args lnf theta1",
      "  quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "  quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight)",
      "ml maximize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-26\\.844189")
  expect_manual_output_match(res, "mpg\\s+-?\\.1039503")
  expect_manual_output_match(res, "weight\\s+-?\\.0023355")
  expect_manual_output_match(res, "_cons\\s+8\\.275464")
})
