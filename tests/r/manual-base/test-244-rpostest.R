# Stata 19 Base Reference Manual — postestimation overview
# https://www.stata.com/manuals/rpostest.pdf
#
# The overview lists lincom as a standard postestimation command; exercise it
# after the [R] regress manual example:
#   use auto.dta
#   regress mpg weight foreign
#   lincom weight

test_that("postest: lincom after regress on auto data", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "lincom weight"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+weight\\s+foreign")
  expect_manual_output_match(res, "weight\\s+-?\\.0065879\\s+\\.0006371")
  expect_manual_output_match(res, "lincom|weight\\s+-?\\.0065879")
})
