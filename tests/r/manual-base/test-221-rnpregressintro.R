# Stata 19 Base Reference Manual — npregress intro
# https://www.stata.com/manuals/rnpregressintro.pdf
#
# Conceptual introduction with no CLI example of its own; exercise the related
# [R] npregress series Example 1 on dui.dta:
#   use dui.dta
#   npregress series citations fines

test_that("npregressintro: manual series example on dui data", {
  res <- run_manual_example(
    c(
      'use "dui.dta", clear',
      "npregress series citations fines"
    ),
    data = "dui"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cubic B-spline estimation\\s+Number of obs\\s*=\\s*500")
  expect_manual_output_match(res, "Criterion: cross-validation\\s+Number of knots\\s*=\\s*3")
  expect_manual_output_match(res, "fines\\s+-8\\.020769\\s+\\.464836\\s+-17\\.26\\s+0\\.000\\s+-8\\.931831\\s+-7\\.109707")
})
