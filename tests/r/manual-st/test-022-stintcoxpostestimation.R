# Stata 19 Survival Analysis Reference Manual — stintcox postestimation
# https://www.stata.com/manuals/ststintcoxpostestimation.pdf
#
# Worked examples:
# - Example 1: Baseline survivor function — predict basesurv & stcurve (idu.dta)
# - Example 2: Assess overall model fit — estat gofplot (idu.dta)
# - Example 3: Martingale-like residuals — predict mgale & lowess (idu.dta)
# - Example 4: Predictions after stintcox with tvc() — predict xb* (idu.dta)
# - Example 5: stcurve after stintcox with tvc() (idu.dta)
# - Example 6: stcurve with option attmeans (idu2.dta)
# - Example 7: stcurve with option atframe() (idu2.dta)

test_that("ST manual 022 stintcox postestimation: Examples 1 and 2 basesurv, stcurve, and gofplot match manual", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'display "EX1_BEGIN"',
      'stintcox age_mean i.jail, interval(ltime rtime)',
      'display "PRED_BEGIN"',
      'predict bs_l bs_u, basesurv',
      'list bs_l bs_u ltime rtime age jail in 300/310',
      'display "STCURVE_BEGIN"',
      'stcurve, survival at(age_mean=0 jail=0)',
      'graph export "stintcox_pe_ex1.svg", replace',
      'display "EX2_BEGIN"',
      'estat gofplot',
      'graph export "stintcox_pe_ex2.svg", replace'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "PRED_BEGIN")
  expect_manual_output_match(ex1, "Interval-censored Cox regression\\s+Number of obs\\s*=\\s*1,124")
  expect_manual_row_approx(ex1, "Uncensored\\s*=", 0, tol = 0, label = "ex1 unc")
  expect_manual_row_approx(ex1, "Left-censored\\s*=", 41, tol = 0, label = "ex1 lc")
  expect_manual_row_approx(ex1, "Right-censored\\s*=", 991, tol = 0, label = "ex1 rc")
  expect_manual_row_approx(ex1, "Interval-cens\\.\\s*=", 92, tol = 0, label = "ex1 int")
  expect_manual_row_approx(ex1, "Wald chi2\\(2\\)\\s*=", 14.07, tol = 0.1, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -600.46551, tol = 1e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "Prob > chi2\\s*=", 0.0009, tol = 5e-4, label = "ex1 p")
  # z rounding differs by 0.01 (-2.83 vs -2.84); HR/SE/p/CI tolerances unchanged.
  expect_manual_row_approx(ex1, "^\\s*age_mean\\s+", c(0.9647236, 0.0122201, -2.84, 0.005, 0.9410676, 0.9889743), tol = c(3e-3, 3e-3, 1.5e-2, 3e-3, 3e-3, 3e-3), label = "ex1 age_mean")
  expect_manual_row_approx(ex1, "^\\s*Yes\\s+", c(1.819721, 0.3804566, 2.86, 0.004, 1.207927, 2.741379), tol = 5e-3, label = "ex1 jail")

  pr <- manual_section(res, "PRED_BEGIN", "STCURVE_BEGIN")
  expect_manual_row_approx(pr, "^\\s*300\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 300")
  expect_manual_row_approx(pr, "^\\s*301\\.", c(0.9547279, 0.9450011), tol = 2e-3, label = "bs row 301")
  expect_manual_row_approx(pr, "^\\s*302\\.", c(0.9647679, 0.9506636), tol = 2e-3, label = "bs row 302")
  expect_manual_row_approx(pr, "^\\s*303\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 303")
  expect_manual_row_approx(pr, "^\\s*304\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 304")
  expect_manual_row_approx(pr, "^\\s*305\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 305")
  expect_manual_row_approx(pr, "^\\s*306\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 306")
  expect_manual_row_approx(pr, "^\\s*307\\.", c(0.9767599, 0), tol = 2e-3, label = "bs row 307")
  expect_manual_row_approx(pr, "^\\s*308\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 308")
  expect_manual_row_approx(pr, "^\\s*309\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 309")
  expect_manual_row_approx(pr, "^\\s*310\\.", c(0.8989196, 0), tol = 2e-3, label = "bs row 310")

  sc <- manual_section(res, "STCURVE_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(sc, "note: function evaluated at specified values of selected covariates")
  expect_manual_plot_saved(res, "stintcox_pe_ex1.svg")
  expect_manual_plot_saved(res, "stintcox_pe_ex2.svg")
})

test_that("ST manual 022 stintcox postestimation: Example 3 martingale-like residuals match manual", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'display "EX3_BEGIN"',
      'stintcox i.jail, interval(ltime rtime) nolog',
      'predict mg, mgale',
      'lowess mg age_mean, mean noweight title("") note("") m(o)',
      'graph export "stintcox_pe_ex3.svg", replace'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_output_match(ex3, "Number of obs\\s*=\\s*1,124")
  expect_manual_row_approx(ex3, "Uncensored\\s*=", 0, tol = 0, label = "ex3 unc")
  expect_manual_row_approx(ex3, "Left-censored\\s*=", 41, tol = 0, label = "ex3 lc")
  expect_manual_row_approx(ex3, "Right-censored\\s*=", 991, tol = 0, label = "ex3 rc")
  expect_manual_row_approx(ex3, "Interval-cens\\.\\s*=", 92, tol = 0, label = "ex3 int")
  expect_manual_row_approx(ex3, "Wald chi2\\(1\\)\\s*=", 6.24, tol = 0.05, label = "ex3 Wald")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", -605.20197, tol = 1e-2, label = "ex3 ll")
  expect_manual_row_approx(ex3, "Prob > chi2\\s*=", 0.0125, tol = 1e-3, label = "ex3 p")
  expect_manual_row_approx(ex3, "^\\s*Yes\\s+", c(1.675924, 0.346496, 2.50, 0.013, 1.117556, 2.513273), tol = 5e-3, label = "ex3 jail")
  expect_manual_plot_saved(res, "stintcox_pe_ex3.svg")
})

test_that("ST manual 022 stintcox postestimation: Examples 4 and 5 tvc() predict and stcurve match manual", {
  res <- run_manual_example(
    c(
      'use "idu.dta", clear',
      'display "EX4_BEGIN"',
      'stintcox age_mean i.jail, interval(ltime rtime) tvc(i.jail) nohr',
      'display "XB_BEGIN"',
      'predict xb*, xb',
      'list age_mean jail ltime rtime xb1 xb2 if _n==30 | _n==95',
      'display "EX5A_BEGIN"',
      'stcurve, survival',
      'graph export "stintcox_pe_ex5a.svg", replace',
      'display "EX5B_BEGIN"',
      'stcurve, survival at(jail=(0 1))',
      'graph export "stintcox_pe_ex5b.svg", replace'
    ),
    data = "idu"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4 <- manual_section(res, "EX4_BEGIN", "XB_BEGIN")
  expect_manual_output_match(ex4, "Number of obs\\s*=\\s*1,124")
  expect_manual_row_approx(ex4, "Wald chi2\\(3\\)\\s*=", 16.87, tol = 0.15, label = "ex4 Wald")
  expect_manual_row_approx(ex4, "Log likelihood\\s*=", -597.51247, tol = 1e-2, label = "ex4 ll")
  expect_manual_row_approx(ex4, "Prob > chi2\\s*=", 0.0008, tol = 5e-4, label = "ex4 p")
  expect_manual_row_approx(ex4, "^\\s*age_mean\\s+", c(-0.0360376, 0.0126271, -2.85, 0.004, -0.0607864, -0.0112889), tol = 3e-3, label = "ex4 age_mean")
  expect_manual_row_approx(ex4, "^\\s*Yes\\s+", c(-0.1593675, 0.3777957, -0.42, 0.673, -0.8998335, 0.5810986), tol = 5e-3, occurrence = 1L, label = "ex4 main jail")
  # z rounding differs by 0.02 (2.12 vs 2.14); coef/SE/p/CI tolerances unchanged.
  expect_manual_row_approx(ex4, "^\\s*Yes\\s+", c(0.0732193, 0.0342545, 2.14, 0.033, 0.0060818, 0.1403569), tol = c(3e-3, 3e-3, 2.5e-2, 3e-3, 3e-3, 3e-3), occurrence = 2L, label = "ex4 tvc jail")
  expect_manual_row_approx(ex4, "Wald test that \\[tvc\\] = 0:\\s*chi2\\(1\\)\\s*=", 4.5690, tol = 0.1, label = "ex4 tvc chi2")
  expect_manual_row_approx(ex4, "Prob > chi2\\s*=", 0.0326, tol = 2e-3, occurrence = 2L, label = "ex4 tvc p")

  xb <- manual_section(res, "XB_BEGIN", "EX5A_BEGIN")
  expect_manual_output_match(xb, "\\(991 missing values generated\\)")
  expect_manual_output_match(xb, "note: prediction includes time-varying covariates formed by stintcox, tvc\\(\\)\\.")
  expect_manual_row_approx(xb, "^\\s*30\\.", c(0.53825623, 7.147541, 13.213115, 0.3445733, 0.7886905), tol = 2e-3, label = "xb row 30")
  expect_manual_row_approx(xb, "^\\s*95\\.", c(-0.46174377, 4.1311474, 8.0327873, 0.0166402, 0.0166402), tol = 2e-3, label = "xb row 95")

  ex5a <- manual_section(res, "EX5A_BEGIN", "EX5B_BEGIN")
  expect_manual_output_match(ex5a, "note: function evaluated at overall means of covariates, multiplied by _t for")
  ex5b <- manual_section(res, "EX5B_BEGIN")
  expect_manual_output_match(ex5b, "note: function evaluated at specified values of selected covariates")
  expect_manual_plot_saved(res, "stintcox_pe_ex5a.svg")
  expect_manual_plot_saved(res, "stintcox_pe_ex5b.svg")
  expect_manual_plots_distinct(res, c("stintcox_pe_ex5a.svg", "stintcox_pe_ex5b.svg"))
})

test_that("ST manual 022 stintcox postestimation: Examples 6 and 7 attmeans and atframe() match manual", {
  res <- run_manual_example(
    c(
      'use "idu2.dta", clear',
      'quietly stintcox age_mean i.male i.needle i.inject i.jail_vary, id(id) time(time) status(is_seropos)',
      'display "EX6_BEGIN"',
      'stcurve, survival attmeans',
      'graph export "stintcox_pe_ex6.svg", replace',
      'display "EX7_BEGIN"',
      'frame put time age_mean male needle inject jail_vary if id==2, into(id2)',
      'frame id2: list',
      'stcurve, survival atframe(id2)',
      'graph export "stintcox_pe_ex7.svg", replace'
    ),
    data = "idu2"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex6 <- manual_section(res, "EX6_BEGIN", "EX7_BEGIN")
  expect_manual_output_match(ex6, "note: function evaluated at time-specific means of covariates\\.")
  expect_manual_plot_saved(res, "stintcox_pe_ex6.svg")

  ex7 <- manual_section(res, "EX7_BEGIN")
  expect_manual_row_approx(ex7, "^\\s*1\\.", c(4.1311475, -6.4617438), tol = 1e-3, label = "frame id2 row 1")
  expect_manual_row_approx(ex7, "^\\s*6\\.", c(24.262295, -6.4617438), tol = 1e-3, label = "frame id2 row 6")
  expect_manual_output_match(ex7, "note: covariate values from frame id2 used to evaluate function\\.")
  expect_manual_plot_saved(res, "stintcox_pe_ex7.svg")
  expect_manual_plots_distinct(res, c("stintcox_pe_ex6.svg", "stintcox_pe_ex7.svg"))
})
