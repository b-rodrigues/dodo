# Stata 19 Meta-Analysis Reference Manual — meta trimfill
# https://www.stata.com/manuals/metametatrimfill.pdf
#
# Examples 1-4: default linear estimator (left), funnel & contour-enhanced
# funnel plot, mixed itermethod(fixed) poolmethod(dlaird), and estimator(run).

test_that("meta trimfill examples 1-4: linear, funnel, mixed methods, and run estimator", {
  res <- run_manual_example(
    c(
      'use "metatrim.dta", clear',
      "meta set stdmdiff se",
      'display "EX1"',
      "meta trimfill",
      'display "E1_KT=" r(K_total)',
      'display "E1_KO=" r(K_observed)',
      'display "E1_KI=" r(K_imputed)',
      'display "E1_CONV=" r(converged)',
      'display "EX2"',
      "meta trimfill, funnel",
      'graph export "trim_funnel.svg", replace',
      "quietly meta trimfill, funnel(contour(1 5 10))",
      'graph export "trim_contour.svg", replace',
      'display "EX3"',
      "meta trimfill, itermethod(fixed) poolmethod(dlaird)",
      'display "EX4"',
      "meta trimfill, estimator(run)"
    ),
    data = "metatrim"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Linear estimator, imputing on the left")
  expect_manual_output_match(e1, "Number of studies\\s+=\\s+19")
  expect_manual_output_match(e1, "observed\\s+=\\s+16")
  expect_manual_output_match(e1, "imputed\\s+=\\s+3")
  expect_manual_row_approx(e1, "^\\s*Observed\\s+", c(0.119, -0.018, 0.256), tol = 2e-3)
  expect_manual_row_approx(e1, "Observed \\+ Imputed", c(0.034, -0.150, 0.219), tol = 2e-3)
  expect_manual_num_approx(res, "E1_KT", 19, tol = 1e-12)
  expect_manual_num_approx(res, "E1_KO", 16, tol = 1e-12)
  expect_manual_num_approx(res, "E1_KI", 3, tol = 1e-12)
  expect_manual_num_approx(res, "E1_CONV", 1, tol = 1e-12)

  expect_manual_plot_saved(res, "trim_funnel.svg")
  expect_manual_plot_saved(res, "trim_contour.svg")

  e3 <- manual_section(res, "EX3", "EX4")
  expect_manual_output_match(e3, "observed\\s+=\\s+16")
  expect_manual_output_match(e3, "imputed\\s+=\\s+3")
  expect_manual_row_approx(e3, "^\\s*Observed\\s+", c(0.117, -0.016, 0.249), tol = 2e-3)
  expect_manual_row_approx(e3, "Observed \\+ Imputed", c(0.033, -0.120, 0.186), tol = 2e-3)

  e4 <- manual_section(res, "EX4")
  expect_manual_output_match(e4, "Run estimator, imputing on the left")
  expect_manual_output_match(e4, "Number of studies\\s+=\\s+18")
  expect_manual_output_match(e4, "imputed\\s+=\\s+2")
  expect_manual_row_approx(e4, "^\\s*Observed\\s+", c(0.119, -0.018, 0.256), tol = 2e-3)
  expect_manual_row_approx(e4, "Observed \\+ Imputed", c(0.059, -0.124, 0.242), tol = 2e-3)
})
