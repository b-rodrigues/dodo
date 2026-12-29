# Manual reference: Stata 19 [XT] xtstreg
# Official PDF: https://www.stata.com/manuals/xtxtstreg.pdf
#
# Random-effects parametric survival models (exponential, Weibull, lognormal,
# loglogistic, gamma) with panel-level normal random effects N(0, sigma_u^2).
# Requires both xtset and stset; subjects (stset id()) must be nested within
# xtset panels; delayed entry and gaps are not allowed.
# Key options: distribution(distname) (required), time (AFT metric for
# exponential/weibull only), nohr, tratio, offset(), constraints(),
# vce(oim|robust|cluster|bootstrap|jackknife), intmethod(mvaghermite|ghermite),
# intpoints(#) (default 12), lrmodel, noshow, startgrid(), nodisplay.
# Stored results nuances: e(cmd) is "gsem", e(cmd2) is "xtstreg"; table displays
# /sigma2_u (variance), whereas e(sigma_u) stores panel-level SD (sqrt(sigma2_u)).

test_that("[XT] xtstreg Example 1: random-effects Weibull PH model (catheter)", {
  code <- '
use "catheter.dta", clear
display "===STSET==="
stset
display "===XTSET==="
xtset patient
display "===EX1==="
xtstreg age female, distribution(weibull)
matrix RT = r(table)
display "E_CMD=" e(cmd)
display "E_CMD2=" e(cmd2)
display "E_DEPVAR=" e(depvar)
display "E_IVAR=" e(ivar)
display "E_DIST=" e(distribution)
display "E_INTMETHOD=" e(intmethod)
display "E_CHI2TYPE=" e(chi2type)
display "E_FRM2=" e(frm2)
display "E_N=" e(N)
display "E_NG=" e(N_g)
display "E_GMIN=" e(g_min)
display "E_GAVG=" e(g_avg)
display "E_GMAX=" e(g_max)
display "E_DFM=" e(df_m)
display "E_NQUAD=" e(n_quad)
display "E_CONVERGED=" e(converged)
display "E_LL=" e(ll)
display "E_LLC=" e(ll_c)
display "E_CHI2=" e(chi2)
display "E_P=" e(p)
display "E_CHI2C=" e(chi2_c)
display "E_SIGMAU=" e(sigma_u)
display "RT_COLS=" colsof(RT)
display "===END==="
'
  res <- run_manual_example(code, data = c("catheter"))

  st <- manual_section(res, "===STSET===", "===XTSET===")
  expect_manual_output_match(st, "Failure event:\\s*infect!=0 & infect<\\.")
  expect_manual_output_match(st, "Observed time interval:\\s*\\(0,\\s*time\\]")
  expect_manual_output_match(st, "Exit on or before:\\s*failure")
  expect_manual_output_match(st, "\\b76\\s+total observations")
  expect_manual_output_match(st, "\\b0\\s+exclusions")
  expect_manual_output_match(st, "\\b76\\s+observations remaining, representing")
  expect_manual_output_match(st, "\\b58\\s+failures in single-record/single-failure data")
  expect_manual_output_match(st, "7,424\\s+total analysis time at risk and under observation")
  expect_manual_output_match(st, "At risk from t\\s*=\\s*0\\b")
  expect_manual_output_match(st, "Earliest observed entry t\\s*=\\s*0\\b")
  expect_manual_output_match(st, "Last observed exit t\\s*=\\s*562\\b")

  xt <- manual_section(res, "===XTSET===", "===EX1===")
  expect_manual_output_match(xt, "Panel variable:\\s*patient\\s*\\(balanced\\)")

  ex1 <- manual_section(res, "===EX1===", "===END===")
  expect_manual_output_match(ex1, "Failure _d:\\s*infect")
  expect_manual_output_match(ex1, "Analysis time _t:\\s*time")
  expect_manual_output_match(ex1, "Random-effects Weibull PH regression")
  expect_manual_output_match(ex1, "Number of obs\\s*=\\s*76\\b")
  expect_manual_output_match(ex1, "Group variable:\\s*patient\\b")
  expect_manual_output_match(ex1, "Number of groups\\s*=\\s*38\\b")
  expect_manual_output_match(ex1, "min\\s*=\\s*2\\b")
  expect_manual_output_match(ex1, "avg\\s*=\\s*2\\.0\\b")
  expect_manual_output_match(ex1, "max\\s*=\\s*2\\b")
  expect_manual_output_match(ex1, "Integration method:\\s*mvaghermite")
  expect_manual_output_match(ex1, "Integration pts\\.\\s*=\\s*12\\b")
  expect_manual_output_match(ex1, "Wald chi2\\(2\\)\\s*=\\s*10\\.17\\b")
  expect_manual_output_match(ex1, "Log likelihood\\s*=\\s*-329\\.87938")
  expect_manual_output_match(ex1, "Prob > chi2\\s*=\\s*0\\.0062")
  expect_manual_output_match(ex1, "Haz\\. ratio")

  # Coefficient table: Haz. ratio, Std. err., z, P>|z|, [95% conf. interval]
  expect_manual_row_approx(
    ex1, "^\\s*age\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))",
    c(1.007329, 0.0137828, 0.53, 0.594, 0.9806742, 1.034708),
    tol = 1e-3, label = "age"
  )
  expect_manual_row_approx(
    ex1, "^\\s*female\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))",
    c(0.1910581, 0.0999004, -3.17, 0.002, 0.0685629, 0.5324042),
    tol = 1e-3, label = "female"
  )
  expect_manual_row_approx(
    ex1, "^\\s*_cons\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))",
    c(0.0073346, 0.0072307, -4.99, 0.000, 0.0010623, 0.0506427),
    tol = 1e-3, label = "_cons"
  )
  # Auxiliary parameters: Estimate, Std. err., [95% conf. interval]
  expect_manual_row_approx(
    ex1, "^\\s*/ln_p\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))",
    c(0.222825, 0.1386296, -0.0488841, 0.494534),
    tol = 1e-3, label = "/ln_p"
  )
  # Exact 24-pt adaptive GH + analytical-gradient Hessian in R (task-2819):
  #   /sigma2_u = 0.8234967 (SE 0.4809666), CI [0.2621284, 2.5870785].
  expect_manual_row_approx(
    ex1, "^\\s*/sigma2_u\\s*(?:[|│]\\s*)?(?=-?(?:\\d|\\.))",
    c(0.8234583, 0.4812598, 0.2619194, 2.588902),
    tol = c(1e-3, 1e-3, 1e-3, 3e-3), label = "/sigma2_u"
  )

  expect_manual_output_match(ex1, "Note: Estimates are transformed only in the first equation to hazard ratios\\.")
  expect_manual_output_match(ex1, "Note: _cons estimates baseline hazard \\(conditional on zero random effects\\)\\.")
  expect_manual_output_match(ex1, "LR test vs\\. Weibull model:\\s*chibar2\\(01\\)\\s*=\\s*9\\.40\\s+Prob >= chibar2\\s*=\\s*0\\.0011")

  # Stored e() and r(table) results
  expect_equal(manual_tag(ex1, "E_CMD"), "gsem")
  expect_equal(manual_tag(ex1, "E_CMD2"), "xtstreg")
  expect_equal(manual_tag(ex1, "E_DEPVAR"), "_t")
  expect_equal(manual_tag(ex1, "E_IVAR"), "patient")
  expect_equal(manual_tag(ex1, "E_DIST"), "weibull")
  expect_equal(manual_tag(ex1, "E_INTMETHOD"), "mvaghermite")
  expect_equal(manual_tag(ex1, "E_CHI2TYPE"), "Wald")
  expect_equal(manual_tag(ex1, "E_FRM2"), "hazard")
  expect_manual_num_approx(ex1, "E_N", 76, tol = 0)
  expect_manual_num_approx(ex1, "E_NG", 38, tol = 0)
  expect_manual_num_approx(ex1, "E_GMIN", 2, tol = 0)
  expect_manual_num_approx(ex1, "E_GAVG", 2, tol = 1e-6)
  expect_manual_num_approx(ex1, "E_GMAX", 2, tol = 0)
  expect_manual_num_approx(ex1, "E_DFM", 2, tol = 0)
  expect_manual_num_approx(ex1, "E_NQUAD", 12, tol = 0)
  expect_manual_num_approx(ex1, "E_CONVERGED", 1, tol = 0)
  expect_manual_num_approx(ex1, "E_LL", -329.87938, tol = 1e-4)
  expect_manual_num_approx(ex1, "E_LLC", -334.57944, tol = 1e-4)
  expect_manual_num_approx(ex1, "E_CHI2", 10.17, tol = 1e-2)
  expect_manual_num_approx(ex1, "E_P", 0.0062, tol = 1e-4)
  expect_manual_num_approx(ex1, "E_CHI2C", 9.40, tol = 1e-2)
  # e(sigma_u) is panel-level SD = sqrt(/sigma2_u)
  expect_manual_num_approx(ex1, "E_SIGMAU", sqrt(0.8234583), tol = 1e-3)
  expect_true(is.finite(manual_num(ex1, "RT_COLS")) && manual_num(ex1, "RT_COLS") >= 5)
})
