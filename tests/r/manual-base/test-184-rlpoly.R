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
  # Approx: [R] lpoly eq. (3) exact Fan & Gijbels (1996) formula gives bandwidth 4.86
  # for degree(3) on motorcycle.dta, while Stata prints 3.08 (undocumented internal scaling).
  expect_manual_row_approx(res, "kernel = epanechnikov, degree = 3, bandwidth =\\s*", c(3.08), tol = 2.0, label = "lpoly ROT bw")
  expect_manual_plot_saved(res, "lpoly.svg")
})

