# Stata 19 Base Reference Manual — totalpostestimation
# https://www.stata.com/manuals/rtotalpostestimation.pdf
#
#   use "total.dta"
#   total heartatk [pw=swgt], over(sex)
#   test heartatk@1.sex = 2 * heartatk@2.sex

test_that("totalpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "total.dta", clear',
      "total heartatk [pw=swgt], over(sex)",
      "test heartatk@1.sex = 2 * heartatk@2.sex"
    )
    , data = c("total")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s+1,\\s+4945\\)\\s+=\\s+1\\.25")
  expect_manual_output_match(res, "Prob > F =\\s+0\\.2643")
})

