# Stata 19 Survival Analysis Reference Manual — streg postestimation
# https://www.stata.com/manuals/ststregpostestimation.pdf
#
# Worked examples:
# - Example 1: Predicted median survival time and log-median survival time (kva.dta)
# - Example 2: Cox-Snell residuals via estat gofplot, km for 4 distributions (cancer.dta)
# - Example 3: Deviance residuals plot for lognormal model (cancer.dta)

test_that("ST manual 033 streg postestimation: Example 1 median time and lntime (kva.dta)", {
  res <- run_manual_example(
    c(
      'use "kva.dta", clear',
      'stset failtime',
      'display "EX1_FIT_BEGIN"',
      'streg load bearings, distribution(weibull) nolog',
      'display "EX1_PRED_BEGIN"',
      'predict time, time',
      'predict lntime, lntime',
      'format time lntime %9.4f',
      'list failtime load bearings time lntime'
    ),
    data = "kva"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX1_FIT_BEGIN", "EX1_PRED_BEGIN")
  expect_manual_output_match(fit, "Weibull PH regression")
  expect_manual_row_approx(fit, "LR chi2\\(2\\)\\s*=", 30.27, tol = 0.05, label = "ex1 LR chi2")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", 5.6934189, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(fit, "^\\s*load\\s+", c(1.599315, 0.1883807, 3.99, 0.000, 1.269616, 2.014631), tol = 1e-3, label = "ex1 load")
  expect_manual_row_approx(fit, "^\\s*bearings\\s+", c(0.1887995, 0.1312109, -2.40, 0.016, 0.0483546, 0.7371644), tol = 1e-3, label = "ex1 bearings")
  expect_manual_row_approx(fit, "^\\s*/ln_p\\s+", c(2.051552, 0.2317074, 8.85, 0.000, 1.597414, 2.505691), tol = 1e-3, label = "ex1 ln_p")

  pred <- manual_section(res, "EX1_PRED_BEGIN")
  expect_manual_output_match(pred, "\\(option median time assumed; predicted median time\\)")
  expect_manual_output_match(pred, "\\(option median lntime assumed; predicted median log time\\)")
  expect_manual_row_approx(pred, "^\\s*1\\.\\s+", c(100, 15, 0, 127.5586, 4.8486), tol = 1e-2, label = "ex1 row 1")
  expect_manual_row_approx(pred, "^\\s*2\\.\\s+", c(140, 15, 1, 158.0407, 5.0629), tol = 1e-2, label = "ex1 row 2")
  expect_manual_row_approx(pred, "^\\s*3\\.\\s+", c(97, 20, 0, 94.3292, 4.5468), tol = 1e-2, label = "ex1 row 3")
  expect_manual_row_approx(pred, "^\\s*4\\.\\s+", c(122, 20, 1, 116.8707, 4.7611), tol = 1e-2, label = "ex1 row 4")
  expect_manual_row_approx(pred, "^\\s*5\\.\\s+", c(84, 25, 0, 69.7562, 4.2450), tol = 1e-2, label = "ex1 row 5")
  expect_manual_row_approx(pred, "^\\s*6\\.\\s+", c(100, 25, 1, 86.4255, 4.4593), tol = 1e-2, label = "ex1 row 6")
  expect_manual_row_approx(pred, "^\\s*7\\.\\s+", c(54, 30, 0, 51.5845, 3.9432), tol = 1e-2, label = "ex1 row 7")
  expect_manual_row_approx(pred, "^\\s*8\\.\\s+", c(52, 30, 1, 63.9114, 4.1575), tol = 1e-2, label = "ex1 row 8")
  expect_manual_row_approx(pred, "^\\s*9\\.\\s+", c(40, 35, 0, 38.1466, 3.6414), tol = 1e-2, label = "ex1 row 9")
  expect_manual_row_approx(pred, "^\\s*10\\.\\s+", c(55, 35, 1, 47.2623, 3.8557), tol = 1e-2, label = "ex1 row 10")
  expect_manual_row_approx(pred, "^\\s*11\\.\\s+", c(22, 40, 0, 28.2093, 3.3397), tol = 1e-2, label = "ex1 row 11")
  expect_manual_row_approx(pred, "^\\s*12\\.\\s+", c(30, 40, 1, 34.9504, 3.5539), tol = 1e-2, label = "ex1 row 12")
})

test_that("ST manual 033 streg postestimation: Examples 2 and 3 gofplot and deviance residuals (cancer.dta)", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'replace drug = drug==2 | drug==3',
      'quietly stset studytime, failure(died)',
      'display "EX2_EXP_BEGIN"',
      'quietly streg age drug, distribution(exp)',
      'estat gofplot, km',
      'graph export "stregpe_ex2_gof_exp.svg", replace',
      'display "EX2_WB_BEGIN"',
      'quietly streg age drug, distribution(weibull)',
      'estat gofplot, km',
      'graph export "stregpe_ex2_gof_weibull.svg", replace',
      'display "EX2_LL_BEGIN"',
      'quietly streg age drug, distribution(llogistic)',
      'estat gofplot, km',
      'graph export "stregpe_ex2_gof_llogistic.svg", replace',
      'display "EX2_LN_BEGIN"',
      'quietly streg age drug, distribution(lnormal)',
      'estat gofplot, km',
      'graph export "stregpe_ex2_gof_lnormal.svg", replace',
      'display "EX3_DEV_BEGIN"',
      'quietly streg age drug, distribution(lnormal)',
      'predict dev, deviance',
      'scatter dev studytime, yline(0) m(o)',
      'graph export "stregpe_ex3_deviance.svg", replace'
    ),
    data = "cancer"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stregpe_ex2_gof_exp.svg")
  expect_manual_plot_saved(res, "stregpe_ex2_gof_weibull.svg")
  expect_manual_plot_saved(res, "stregpe_ex2_gof_llogistic.svg")
  expect_manual_plot_saved(res, "stregpe_ex2_gof_lnormal.svg")
  expect_manual_plots_distinct(res, c(
    "stregpe_ex2_gof_exp.svg",
    "stregpe_ex2_gof_weibull.svg",
    "stregpe_ex2_gof_llogistic.svg",
    "stregpe_ex2_gof_lnormal.svg"
  ))
  expect_manual_plot_saved(res, "stregpe_ex3_deviance.svg")
})
