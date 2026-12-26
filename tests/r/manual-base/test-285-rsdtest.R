# Stata 19 Base Reference Manual — sdtest
# https://www.stata.com/manuals/rsdtest.pdf
#
#   use "auto.dta", clear
#   sdtest mpg == 5

test_that("sdtest: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sdtest mpg == 5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+5\\.785503\\s+19\\.9569\\s+22\\.63769")
  expect_manual_output_match(res, "chi2\\s*=\\s*97\\.7384")
  expect_manual_output_match(res, "Degrees\\s+of\\s+freedom\\s*=\\s*73")
  expect_manual_output_match(res, "Pr\\(C < c\\)\\s*=\\s*0\\.9717")
  expect_manual_output_match(res, "2\\*Pr\\(C > c\\)\\s*=\\s*0\\.0565")
  expect_manual_output_match(res, "Pr\\(C > c\\)\\s*=\\s*0\\.0283")
})
