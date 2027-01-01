# Stata 19 Multilevel Mixed-Effects Reference Manual — mestreg postestimation
# https://www.stata.com/manuals/memestregpostestimation.pdf
#
# Worked examples:
# - Example 1: Predicting conditional and marginal mean survival time + marginsplot (catheter.dta)
# - Example 2: Predicting survivor functions + stcurve (catheter.dta)
# - Example 3: Comparing marginal hazards + stcurve (catheter.dta)
# - Example 4: Obtaining predictions of random effects + scatter (angina.dta)
# - Example 5: Conditional and marginal hazards (weibre.dta)

test_that("ME manual 029 mestreg postestimation: Examples 1, 2, and 3 catheter.dta match manual", {
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'mestreg age female || patient:, distribution(weibull)',
      'predict m_marg, mean marginal',
      'predict m_cond, mean conditional',
      'sort female age patient',
      'display "MEAN_BEGIN"',
      'list patient female age m_* in 15/20, sepby(patient)',
      'display "MARGINS_BEGIN"',
      'margins, predict(mean marginal) at(female=0 age=(20(5)70)) noatlegend',
      'marginsplot',
      'graph export "ex1_margins.svg", replace',
      'predict S_marg, surv marginal',
      'predict S_cond, surv conditional',
      'sort female age patient _t',
      'display "SURV_BEGIN"',
      'list patient female age _t S_* in 15/20, sepby(patient)',
      'stcurve, surv at1(female=0 age=53) at2(female=1 age=53)',
      'graph export "ex2_stcurve.svg", replace',
      'mestreg age female || patient:, dist(weibull) time',
      'stcurve, hazard at(female=1)',
      'graph save g1, replace',
      'mestreg age female || patient:, dist(gamma)',
      'stcurve, hazard at(female=1)',
      'graph save g2, replace',
      'graph combine g1.gph g2.gph',
      'graph export "ex3_hazard.svg", replace'
    ),
    data = "catheter"
  )

  expect_identical(res$status, 0L, info = res$output)

  mn <- manual_section(res, "MEAN_BEGIN", "MARGINS_BEGIN")
  expect_manual_row_approx(mn, "^\\s*15\\.\\s+", c(29, 0, 53, 52.79355, 22.36027), tol = 0.2, label = "p29 mean")
  expect_manual_row_approx(mn, "^\\s*17\\.\\s+", c(16, 0, 60, 50.67546, 28.01295), tol = 0.2, label = "p16 mean")
  expect_manual_row_approx(mn, "^\\s*19\\.\\s+", c(38, 0, 60, 50.67546, 49.47013), tol = 0.2, label = "p38 mean")

  mg <- manual_section(res, "MARGINS_BEGIN", "SURV_BEGIN")
  expect_manual_row_approx(mg, "^\\s*1\\s+", c(64.03481, 28.99882, 2.21, 0.027), tol = 0.2, label = "at1")
  expect_manual_row_approx(mg, "^\\s*9\\s+", c(50.67546, 20.53852, 2.47, 0.014), tol = 0.2, label = "at9")
  expect_manual_row_approx(mg, "^\\s*11\\s+", c(47.79617, 22.06715, 2.17, 0.030), tol = 0.2, label = "at11")

  sv <- manual_section(res, "SURV_BEGIN")
  expect_manual_row_approx(sv, "^\\s*15\\.\\s+", c(29, 0, 53, 2, 0.9628581, 0.9564017), tol = 5e-3, label = "s15")
  expect_manual_row_approx(sv, "^\\s*16\\.\\s+", c(29, 0, 53, 25, 0.5165027, 0.3493623), tol = 5e-3, label = "s16")
  expect_manual_row_approx(sv, "^\\s*20\\.\\s+", c(38, 0, 60, 63, 0.20487, 0.2900458), tol = 5e-3, label = "s20")

  expect_manual_plot_saved(res, "ex1_margins.svg")
  expect_manual_plot_saved(res, "ex2_stcurve.svg")
  expect_manual_plot_saved(res, "ex3_hazard.svg")
})

test_that("ME manual 029 mestreg postestimation: Example 4 angina.dta random effects plot matches manual", {
  res <- run_manual_example(
    c(
      'use "angina.dta", clear',
      'mestreg occasion##treat || pid: i.treat, distribution(weibull) covariance(unstructured) nofvlabel',
      'predict re*, reffects',
      'twoway scatter re1 re2, ytitle(EB means for random coefficient) xtitle(EB means for random intercept)',
      'graph export "ex4_angina.svg", replace'
    ),
    data = "angina"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "ex4_angina.svg")
})

test_that("ME manual 029 mestreg postestimation: Example 5 weibre.dta PH check matches manual", {
  res <- run_manual_example(
    c(
      'use "weibre.dta", clear',
      'mestreg i.x || group:, distribution(weibull) nolog',
      'predict hcond, hazard conditional(ebmeans)',
      'gen loghcond0 = log(hcond) if x==0',
      'gen loghcond1 = log(hcond) if x==1',
      'gen zcond = loghcond0 + _b[_t:1.x]',
      'sort _t group',
      'twoway line loghcond0 loghcond1 zcond _t if group==1',
      'graph export "ex5_cond.svg", replace',
      'predict hmarg, hazard marginal',
      'gen loghmarg0 = log(hmarg) if x==0',
      'gen loghmarg1 = log(hmarg) if x==1',
      'gen zmarg = loghmarg0 + _b[_t:1.x]',
      'sort _t group',
      'twoway line loghmarg0 loghmarg1 zmarg _t',
      'graph export "ex5_marg.svg", replace'
    ),
    data = "weibre"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*100,000")
  expect_manual_row_approx(res, "Wald chi2\\(1\\)\\s*=", 21447.86, tol = 20.0, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", 175196.47, tol = 1.0, label = "ll")
  expect_manual_row_approx(res, "^\\s*1\\.x\\s+", c(2.713138, 0.0184908, 146.45, 0.000), tol = 5e-3, label = "1.x HR")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2.564135, 0.0797385, 30.28, 0.000), tol = 1e-2, label = "_cons HR")
  expect_manual_row_approx(res, "/ln_p\\s+", c(-0.6925791, 0.0024746), tol = 2e-3, label = "ln_p")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.472804, 0.0303096), tol = 5e-3, label = "group var")
  expect_manual_row_approx(res, "chibar2\\(01\\)\\s*=", 35800.39, tol = 10.0, label = "chibar2")
  expect_manual_plot_saved(res, "ex5_cond.svg")
  expect_manual_plot_saved(res, "ex5_marg.svg")
})
