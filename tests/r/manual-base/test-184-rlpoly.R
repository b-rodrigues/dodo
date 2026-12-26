# Stata 19 Base Reference Manual — lpoly
# https://www.stata.com/manuals/rlpoly.pdf
#
#   use "motorcycle.dta"
#   lpoly accel time, degree(3)

test_that("lpoly: manual example output", {
  res <- run_manual_example(
    c(
      'use "motorcycle.dta", clear',
      "lpoly accel time, degree(3) saving(lpoly.gph, replace)",
      "graph export lpoly.svg, replace"
    )
    , data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "kernel = epanechnikov, degree = 3, bandwidth = 3\\.08")
  expect_manual_plot_saved(res, "lpoly.svg")
})

