# Stata 19 Item Response Theory Reference Manual — Control Panel
# https://www.stata.com/manuals/irtirtcontrolpanel.pdf
#
# Reproduces the CLI commands emitted by the IRT Control Panel walkthrough
# (masc1.dta: irt 1pl q1..q9, estat report, sort(b) byparm, irtgraph icc).

test_that("IRT manual 002 control panel: CLI equivalent workflow matches manual", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 1pl q1 q2 q3 q4 q5 q6 q7 q8 q9",
      'display "LL=" %16.12g e(ll)',
      "estat report, sort(b) byparm",
      "irtgraph icc",
      'graph export "cp_icc.svg", replace'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL", -4142.3516, tol = 1e-3)
  expect_manual_output_match(res, "One-parameter logistic model\\s+Number of obs\\s*=\\s*800")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.852123, 0.0458445, 18.59, 0.000, 0.7622695, 0.9419765), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*q8\\s+", c(-2.413443, 0.1691832, -14.27, 0.000, -2.745036, -2.08185), tol = 2e-3)
  expect_manual_row_approx(res, "^\\s*q3\\s+", c(-1.817693, 0.1399523, -12.99, 0.000, -2.091994, -1.543391), tol = 2e-3)
  expect_manual_row_approx(res, "^\\s*q5\\s+", c(1.652719, 0.1329494, 12.43, 0.000, 1.392144, 1.913295), tol = 2e-3)
  expect_manual_plot_saved(res, "cp_icc.svg")
})
