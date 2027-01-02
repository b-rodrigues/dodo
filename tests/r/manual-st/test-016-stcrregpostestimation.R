# Stata 19 Survival Analysis Reference Manual — stcrreg postestimation
# https://www.stata.com/manuals/ststcrregpostestimation.pdf
#
# Worked examples:
# - Example 1: Baseline cumulative subhazard and baseline CIF + stcurve (hypoxia.dta)
# - Example 2: Null models / nonparametric CIF estimates (hiv_si.dta)
# - Example 3: DFBETAs influence plot (hypoxia.dta)

test_that("ST manual 016 stcrreg postestimation: Example 1 baseline functions (hypoxia.dta)", {
  res <- run_manual_example(
    c(
      'use "hypoxia.dta", clear',
      'stset dftime, failure(failtype == 1)',
      'display "EX1_FIT_BEGIN"',
      'stcrreg ifp tumsize pelnode, compete(failtype == 2)',
      'predict bch, basecsh',
      'predict bcif, basecif',
      'display "EX1_LIST_BEGIN"',
      'list dftime failtype ifp tumsize pelnode bch bcif in 1/15',
      'stcurve, cif at(ifp=(5 20) pelnode=0)',
      'graph export "stcrregpe_ex1_cif.svg", replace'
    ),
    data = "hypoxia"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "EX1_FIT_BEGIN", "EX1_LIST_BEGIN")
  expect_manual_row_approx(fit, "No\\. of obs\\s*=", 109, tol = 0, label = "ex1 N")
  expect_manual_row_approx(fit, "No\\. failed\\s*=", 33, tol = 0, label = "ex1 fail")
  expect_manual_row_approx(fit, "No\\. competing\\s*=", 17, tol = 0, label = "ex1 comp")
  expect_manual_row_approx(fit, "No\\. censored\\s*=", 59, tol = 0, label = "ex1 cens")
  expect_manual_row_approx(fit, "Wald chi2\\(3\\)\\s*=", 33.21, tol = 0.05, label = "ex1 Wald")
  expect_manual_row_approx(fit, "Log pseudolikelihood\\s*=", -138.5308, tol = 1e-3, label = "ex1 ll")
  expect_manual_row_approx(fit, "^\\s*ifp\\s+", c(1.033206, 0.0178938, 1.89, 0.059, 0.9987231, 1.068879), tol = 1e-3, label = "ex1 ifp")
  expect_manual_row_approx(fit, "^\\s*tumsize\\s+", c(1.297332, 0.1271191, 2.66, 0.008, 1.070646, 1.572013), tol = 1e-3, label = "ex1 tumsize")
  expect_manual_row_approx(fit, "^\\s*pelnode\\s+", c(0.4588123, 0.1972067, -1.81, 0.070, 0.1975931, 1.065365), tol = 1e-3, label = "ex1 pelnode")

  lst <- manual_section(res, "EX1_LIST_BEGIN")
  expect_manual_row_approx(lst, "^\\s*1\\.\\s+", c(6.152, 0, 8, 7, 1, 0.0658792, 0.063756), tol = 1e-4, label = "ex1 row 1")
  expect_manual_row_approx(lst, "^\\s*2\\.\\s+", c(8.008, 0, 8.2, 2, 1, 0.0813224, 0.0781036), tol = 1e-4, label = "ex1 row 2")
  expect_manual_row_approx(lst, "^\\s*3\\.\\s+", c(0.003, 1, 8.6, 10, 1, 0.0260186, 0.025683), tol = 1e-4, label = "ex1 row 3")
  expect_manual_row_approx(lst, "^\\s*4\\.\\s+", c(1.073, 1, 3.3, 8, 1, 0.0379107, 0.0372011), tol = 1e-4, label = "ex1 row 4")
  expect_manual_row_approx(lst, "^\\s*13\\.\\s+", c(1.35, 1, 18.4, 4, 1, 0.051079, 0.0497964), tol = 1e-4, label = "ex1 row 13")
  expect_manual_row_approx(lst, "^\\s*15\\.\\s+", c(0.512, 2, 21, 10, 0, 0.0260186, 0.025683), tol = 1e-4, label = "ex1 row 15")

  expect_manual_plot_saved(res, "stcrregpe_ex1_cif.svg")
})

test_that("ST manual 016 stcrreg postestimation: Example 2 null models / nonparametric CIF (hiv_si.dta)", {
  res <- run_manual_example(
    c(
      'use "hiv_si.dta", clear',
      'stset time, failure(status == 2)',
      'display "EX2_NULL0_BEGIN"',
      'stcrreg if !ccr5, compete(status == 1) noshow',
      'predict cif_si_0, basecif',
      'label var cif_si_0 "ccr5=0"',
      'display "EX2_NULL1_BEGIN"',
      'stcrreg if ccr5, compete(status == 1) noshow',
      'predict cif_si_1, basecif',
      'label var cif_si_1 "ccr5=1"',
      'twoway line cif_si* _t if _t<13, connect(J J) sort yscale(range(0 0.5)) title(SI) ytitle(Cumulative incidence) xtitle(analysis time)',
      'graph export "stcrregpe_ex2_nonparam_cif.svg", replace'
    ),
    data = "hiv_si"
  )

  expect_identical(res$status, 0L, info = res$output)

  n0 <- manual_section(res, "EX2_NULL0_BEGIN", "EX2_NULL1_BEGIN")
  expect_manual_row_approx(n0, "No\\. of obs\\s*=", 259, tol = 0, label = "ex2 null0 N")
  expect_manual_row_approx(n0, "No\\. failed\\s*=", 84, tol = 0, label = "ex2 null0 fail")
  expect_manual_row_approx(n0, "No\\. competing\\s*=", 101, tol = 0, label = "ex2 null0 comp")
  expect_manual_row_approx(n0, "No\\. censored\\s*=", 74, tol = 0, label = "ex2 null0 cens")
  expect_manual_row_approx(n0, "Wald chi2\\(0\\)\\s*=", 0.00, tol = 0, label = "ex2 null0 Wald")
  expect_manual_row_approx(n0, "Log pseudolikelihood\\s*=", -435.80148, tol = 1e-2, label = "ex2 null0 ll")
  expect_manual_output_match(n0, "\\(65 missing values generated\\)")

  n1 <- manual_section(res, "EX2_NULL1_BEGIN")
  expect_manual_row_approx(n1, "No\\. of obs\\s*=", 65, tol = 0, label = "ex2 null1 N")
  expect_manual_row_approx(n1, "No\\. failed\\s*=", 23, tol = 0, label = "ex2 null1 fail")
  expect_manual_row_approx(n1, "No\\. competing\\s*=", 12, tol = 0, label = "ex2 null1 comp")
  expect_manual_row_approx(n1, "No\\. censored\\s*=", 30, tol = 0, label = "ex2 null1 cens")
  expect_manual_row_approx(n1, "Wald chi2\\(0\\)\\s*=", 0.00, tol = 0, label = "ex2 null1 Wald")
  expect_manual_row_approx(n1, "Log pseudolikelihood\\s*=", -88.306665, tol = 1e-2, label = "ex2 null1 ll")
  expect_manual_output_match(n1, "\\(259 missing values generated\\)")

  expect_manual_plot_saved(res, "stcrregpe_ex2_nonparam_cif.svg")
})

test_that("ST manual 016 stcrreg postestimation: Example 3 DFBETAs (hypoxia.dta)", {
  res <- run_manual_example(
    c(
      'use "hypoxia.dta", clear',
      'stset dftime, failure(failtype == 1)',
      'stcrreg ifp tumsize pelnode, compete(failtype == 2)',
      'predict df*, dfbeta',
      'generate obs = _n',
      'twoway scatter df1 dftime, yline(0) mlabel(obs)',
      'graph export "stcrregpe_ex3_dfbeta1.svg", replace'
    ),
    data = "hypoxia"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "stcrregpe_ex3_dfbeta1.svg")
})
