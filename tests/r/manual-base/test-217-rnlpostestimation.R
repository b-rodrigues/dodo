# Stata 19 Base Reference Manual — nlpostestimation
# https://www.stata.com/manuals/rnlpostestimation.pdf
#
# Example 1:
#   use "auto.dta"
#   nl (mpg = {b0} + {b1}*weight^{gamma=-.5}), variables(weight) nolog
#   predict mpghat
#   scatter mpg weight || line mpghat weight, sort
#   margins, eyex(weight) at(weight = 3000)

test_that("nlpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "nl (mpg = {b0} + {b1}*weight^{gamma=-.5}), variables(weight) nolog",
      "predict mpghat",
      "count if !missing(mpghat)",
      'display "MPGHAT_N=" r(N)',
      "scatter mpg weight || line mpghat weight, sort",
      "graph export nl_fit.svg, replace",
      "margins, eyex(weight) at(weight = 3000)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option yhat assumed; fitted values\\)")
  expect_equal(manual_num(res, "MPGHAT_N"), 74)
  expect_manual_plot_saved(res, "nl_fit.svg")
  expect_manual_output_match(res, "Conditional\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "ey/ex\\s+wrt:\\s+weight")
  # Approx (1e-4 coef/SE/CI, 0.02 on z which rounds -10.455 -> -10.46 vs -10.45).
  expect_manual_row_approx(res, "^\\s*weight\\s*\\|\\s*", c(-0.8408143, 0.0804327, -10.45, 0.000, -0.9984596, -0.683169), tol = c(1e-4, 1e-4, 0.02, 1e-4, 1e-4, 1e-4))
})
