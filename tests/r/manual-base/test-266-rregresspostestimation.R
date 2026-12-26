# Stata 19 Base Reference Manual — regresspostestimation
# https://www.stata.com/manuals/rregresspostestimation.pdf
#
#   use "auto.dta"
#   regress mpg weight foreign
#   predict pmpg
#   summarize pmpg mpg

test_that("regresspostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg weight foreign",
      "predict pmpg",
      "summarize pmpg mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_output_match(res, "pmpg\\s+74\\s+21\\.2973\\s+4\\.709779\\s+9\\.794333\\s+29\\.82151")
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+5\\.785503\\s+12\\s+41")
})

