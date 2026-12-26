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
  # Approx (1e-4): ml optimizer stopping tolerance vs Stata.
  expect_manual_row_approx(res, "^\\s*mpg\\s*\\|", c(-0.1039503), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*weight\\s*\\|", c(-0.0023355), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s*\\|", c(8.275464), tol = 1e-4)
})
