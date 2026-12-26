# Stata 19 Base Reference Manual — qregpostestimation
# https://www.stata.com/manuals/rqregpostestimation.pdf
#
#   use "auto.dta"
#   qreg price weight length foreign, quantile(.25)
#   predict q25
#   qreg price weight length foreign, quantile(.75)
#   predict q75
#   generate iqr1 = q75 - q25
#   iqreg price weight length foreign, quantile(.25 .75)
#   predict iqr2
#   predict stdp, stdp
#   scatter iqr2 length
#   twoway contour iqr2 weight length, level(10)
#   use "auto.dta", clear
#   set seed 1001
#   sqreg price weight length foreign, q(.25 .5 .75) reps(100)
#   estat coefplot weight

test_that("qregpostestimation: Ex 1 predictions and plots", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "qreg price weight length foreign, quantile(.25)",
      "predict q25",
      "qreg price weight length foreign, quantile(.75)",
      "predict q75",
      "generate iqr1 = q75 - q25",
      "iqreg price weight length foreign, quantile(.25 .75)",
      "predict iqr2",
      "predict stdp, stdp",
      "summarize q25 q75 iqr1 iqr2 stdp",
      "scatter iqr2 length",
      "twoway contour iqr2 weight length, level(10)",
      "graph export iqr.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option xb assumed; fitted values")
  # Expected summary stats derived from [R] qreg Ex 3 & Ex 5 coefficients on auto.dta
  # (stdp depends on unseeded reps(20) bootstrap VCE in Ex 1, so only Obs is pinned)
  expect_manual_output_match(res, "q25\\s+74\\s+4843\\.0[12]\\d*\\s+1202\\.33\\d*\\s+1835\\.74\\d*\\s+7649\\.(09|1)\\d*")
  # Approx (0.05): last-digit rounding on predicted quantiles vs Stata.
  expect_manual_row_approx(res, "^\\s*q75\\s+", c(74, 7667.58, 2613.039, 2181.167, 14769.4), tol = 0.05)
  expect_manual_row_approx(res, "^\\s*iqr1\\s+", c(74, 2824.576, 1832.573, -568.074, 8210.307), tol = 0.05)
  expect_manual_row_approx(res, "^\\s*iqr2\\s+", c(74, 2824.575, 1832.573, -568.074, 8210.307), tol = 0.05)
  expect_manual_output_match(res, "stdp\\s+74\\s+[0-9]")
  expect_manual_plot_saved(res, "iqr.svg")
})

test_that("qregpostestimation: Ex 2 sqreg and estat coefplot", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 1001",
      "sqreg price weight length foreign, q(.25 .5 .75) reps(100)",
      "estat coefplot weight",
      "graph export coefplot.svg, replace"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Simultaneous quantile regression\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "bootstrap\\(100\\) SEs")
  expect_manual_output_match(res, "\\.25 Pseudo R2\\s*=\\s*0\\.1697")
  expect_manual_output_match(res, "\\.50 Pseudo R2\\s*=\\s*0\\.2347")
  expect_manual_output_match(res, "\\.75 Pseudo R2\\s*=\\s*0\\.3840")
  expect_manual_plot_saved(res, "coefplot.svg")
})

