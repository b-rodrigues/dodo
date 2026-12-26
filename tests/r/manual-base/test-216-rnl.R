# Stata 19 Base Reference Manual — nl
# https://www.stata.com/manuals/rnl.pdf
#
# Example 1 & substitutable expression program (nlces) on production.dta:
#   use "production.dta", clear
#   summarize lnoutput, meanonly
#   local b0 = round(r(mean),.1)
#   di "b0 = `b0'"
#   nl (lnoutput = {b0=`b0'} - ln({capital:} + {labor:})/{rho=1}),
#       define(capital:{delta=0.5}*capital^(-{rho}))
#       define(labor:(1 - {delta})*labor^(-{rho}))
#   nlcom (1/(1 + _b[/rho]))
#   program nlces, rclass ... end
#   use "production.dta", clear
#   nlces lnoutput capital labor
#   return list
#   nl ces: lnoutput capital labor
#
# Lognormal errors table (Danuso 1991, inline 9 observations):
#   nl (y = 1/({C=1.8} + {A=25}*exp({B=-0.04}*x)))
#   nl (y = 1/({C=1.8} + {A=25}*exp({B=-0.04}*x))), lnlsq(0)
#   nl (yinv = {C=1.8} + {A=25}*exp({B=-0.04}*x))
#   nl (yinv = {C=1.8} + {A=25}*exp({B=-0.04}*x)), lnlsq(0)
#
# Example 2 (auto.dta):
#   use "auto.dta", clear
#   nl (mpg = {b0} + {b1}*price + {b1}*weight + {b1}*displ +
#       {b0}/20*gear_ratio - {b0}/20*foreign + {b1}*length)
#   nlcom _b[/b0]/20
#
# Substitutable expressions (synthetic datasets):
#   nl (y = {b0}*(1 - exp(-{b1}*x)))
#   nl (y = {b0=1}*(1 - exp(-{b1=0.25}*x)))
#   nl (y = {b0=1}*(1 - exp(-{lc: x1 x2 x3, noconstant})))
#   nl (y = {b0=1}*(1 - exp(-({b1}*x1 + {b2}*x2 + {b3}*x3))))
#   nl (y = {b0=1}*(1 - exp(-{lc:}))), define(lc: x1 x2 x3, noconstant)
#   nl (y = {b0=1}*(1 - exp(-{lc: x1 x2 x3, noconstant})) + {lc:x1}*x1 + {lc:x3}*x3)
#   nl (y = {b0=1}*(1 - exp(-{lc: x1 x2 x3, noconstant})) + {lc:})
#
# Exploratory data analysis (auto.dta renamed mpg->y, weight->x):
#   nl (y = {b0} + {b1}*ln(x))
#   nl (y = {b0} + {b1}*sqrt(x))
#
# Built-in functions (exp3), documented options (noconstant, vce(robust/hc2/hc3),
# leave, title/title2, level, from, weights), and error codes (r(480), r(482), r(110)).
#
# Function evaluator program (nlces2) on production.dta:
#   program nlces2 ... end
#   nl ces2 @ lnoutput capital labor, parameters(b0 rho delta) initial(b0 0 rho 1 delta 0.5)
#   nl ces2 @ lnoutput capital labor, nparameters(3) initial(b1 0 b2 1 b3 0.5)
#   matrix myvals = (0, 1, 0.5)
#   nl ces2 @ lnoutput capital labor, nparameters(3) initial(myvals, copy)
#   matrix colnames myvals = b1 b2 b3
#   nl ces2 @ lnoutput capital labor, nparameters(3) initial(myvals)

test_that("nl: manual example 1 CES production function, nlcom, nlces, and stored results", {
  res <- run_manual_example(
    c(
      'use "production.dta", clear',
      "summarize lnoutput, meanonly",
      "local b0 = round(r(mean), .1)",
      'di "b0 = `b0\'"',
      "nl (lnoutput = {b0=`b0'} - ln({capital:} + {labor:})/{rho=1}), define(capital:{delta=0.5}*capital^(-{rho})) define(labor:(1 - {delta})*labor^(-{rho}))",
      'display "E_N=" e(N)',
      'display "E_K=" e(k)',
      'display "E_KEQMOD=" e(k_eq_model)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_DFT=" e(df_t)',
      'display "E_MSS=" e(mss)',
      'display "E_RSS=" e(rss)',
      'display "E_TSS=" e(tss)',
      'display "E_MMS=" e(mms)',
      'display "E_MSR=" e(msr)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_DEV=" e(dev)',
      'display "E_LL=" e(ll)',
      'display "E_CONSJ=" e(cons_j)',
      'display "E_LOGT=" e(log_t)',
      'display "E_GM2=" e(gm_2)',
      'display "E_PROPS=" e(properties)',
      'display "E_RANK=" e(rank)',
      'display "E_CONV=" e(converged)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_TYPE=" e(type)',
      'display "RT_B0=" r(table)[1,1]',
      'display "RT_DELTA=" r(table)[1,2]',
      'display "RT_RHO=" r(table)[1,3]',
      "nlcom (1/(1 + _b[/rho]))",
      "program nlces, rclass",
      "    version 19",
      "    syntax varlist(min=3 max=3) [if]",
      "    local logout : word 1 of `varlist'",
      "    local capital : word 2 of `varlist'",
      "    local labor : word 3 of `varlist'",
      "    tempvar y",
      "    generate double `y' = `logout' + ln(0.5*`capital'^-1 + 0.5*`labor'^-1)",
      "    summarize `y' `if', meanonly",
      "    local b0val = r(mean)",
      '    local capterm "{delta=0.5}*`capital\'^(-1*{rho})"',
      '    local labterm "(1-{delta})*`labor\'^(-1*{rho})"',
      '    local term2 "1/{rho=1}*ln(`capterm\' + `labterm\')"',
      '    return local eq "`logout\' = {b0=`b0val\'} - `term2\'"',
      '    return local title "CES ftn., ln Q=`logout\', K=`capital\', L=`labor\'"',
      "end",
      'use "production.dta", clear',
      "nlces lnoutput capital labor",
      "return list",
      'display "R_TITLE=" r(title)',
      'display "R_EQ=" r(eq)',
      "nl ces: lnoutput capital labor",
      'display "E_TYPE2=" e(type)'
    ),
    data = c("production")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*b0 = 3\\s*$")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+100")
  expect_manual_output_match(res, "Model\\s*\\|\\s*91\\.144992\\s+2\\s+45\\.5724962\\s+R-squared\\s+=\\s+0\\.7563")
  expect_manual_output_match(res, "Residual\\s*\\|\\s*29\\.365806\\s+97\\s+\\.302740263\\s+Adj\\s+R-squared\\s+=\\s+0\\.7513")
  expect_manual_output_match(res, "Total\\s*\\|\\s*120\\.510[78]\\d*\\s+99\\s+1\\.21728079")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*\\.5502(184|2)")
  expect_manual_output_match(res, "Res\\. dev\\.\\s*=\\s*161\\.2538")
  # Approx (1e-4): nonlinear least-squares convergence tolerance vs Stata.
  expect_manual_row_approx(res, "^\\s*/b0\\s*\\|\\s*", c(3.792143, 0.0996809, 38.04, 0.000, 3.594303, 3.989982), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/delta\\s*\\|\\s*", c(0.4823479, 0.0519785, 9.28, 0.000, 0.379185, 0.5855109), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/rho\\s*\\|\\s*", c(1.386944, 0.4725595, 2.93, 0.004, 0.4490446, 2.324844), tol = 2e-4)
  expect_manual_output_match(res, "Note: Parameter b0 is used as a constant term during estimation\\.")
  expect_manual_output_match(res, "_nl_1:\\s*1/\\(1 \\+ _b\\[/rho\\]\\)")
  expect_manual_row_approx(res, "^\\s*_nl_1\\s+", c(0.4189457, 0.0829415, 5.05, 0.000, 0.2563833, 0.581508), tol = 1e-4)
  expect_identical(manual_tag(res, "R_TITLE"), "CES ftn., ln Q=lnoutput, K=capital, L=labor")
  expect_true(grepl("b0=3\\.71160626", manual_tag(res, "R_EQ")))
  expect_manual_output_match(res, "CES ftn\\., ln Q=lnoutput, K=capital, L=labor")

  # Stored e() results documented in Stata 19 Stored results.
  expect_equal(manual_num(res, "E_N"), 100)
  expect_equal(manual_num(res, "E_K"), 3)
  expect_equal(manual_num(res, "E_KEQMOD"), 0)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_DFR"), 97)
  expect_equal(manual_num(res, "E_DFT"), 99)
  expect_equal(manual_num(res, "E_MSS"), 91.144992, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RSS"), 29.365806, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_TSS"), 120.5108, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_MMS"), 45.5724962, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_MSR"), 0.302740263, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_R2"), 0.7563, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2A"), 0.7513, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RMSE"), 0.5502184, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_DEV"), 161.2538, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_LL"), -80.62689, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_CONSJ"), 1)
  expect_equal(manual_num(res, "E_LOGT"), 0)
  expect_equal(manual_num(res, "E_GM2"), 1)
  expect_identical(manual_tag(res, "E_PROPS"), "b V")
  expect_equal(manual_num(res, "E_RANK"), 3)
  expect_equal(manual_num(res, "E_CONV"), 1)
  expect_identical(manual_tag(res, "E_CMD"), "nl")
  expect_identical(manual_tag(res, "E_DEPVAR"), "lnoutput")
  expect_identical(manual_tag(res, "E_TYPE"), "sexpress")
  expect_identical(manual_tag(res, "E_TYPE2"), "sexpprog")
  expect_equal(manual_num(res, "RT_B0"), 3.792143, tolerance = 1e-4)
  expect_equal(manual_num(res, "RT_DELTA"), 0.4823479, tolerance = 1e-4)
  expect_equal(manual_num(res, "RT_RHO"), 1.386944, tolerance = 2e-4)
})

test_that("nl: manual example 2 constrained linear model and nlcom on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "nl (mpg = {b0} + {b1}*price + {b1}*weight + {b1}*displ + {b0}/20*gear_ratio - {b0}/20*foreign + {b1}*length)",
      'display "E_N=" e(N)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_DFT=" e(df_t)',
      'display "E_MSS=" e(mss)',
      'display "E_RSS=" e(rss)',
      'display "E_TSS=" e(tss)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_DEV=" e(dev)',
      "nlcom _b[/b0]/20"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  # Because there is no pure constant term in this constrained equation, Stata
  # reports uncentered ANOVA sums of squares (df_m=2, df_t=74, TSS=36008).
  expect_manual_output_match(res, "Model\\s*\\|\\s*34429\\.478\\s+2\\s+17214\\.7389\\s+R-squared\\s+=\\s+0\\.9562")
  expect_manual_output_match(res, "Residual\\s*\\|\\s*1578\\.5223\\s+72\\s+21\\.9239203\\s+Adj\\s+R-squared\\s+=\\s+0\\.9549")
  expect_manual_output_match(res, "Total\\s*\\|\\s*36008\\s+74\\s+486\\.594595\\s+Res\\. dev\\.\\s+=\\s+436\\.4562")
  expect_manual_row_approx(res, "^\\s*/b0\\s*\\|\\s*", c(26.52229, 1.375178, 19.29, 0.000, 23.78092, 29.26365), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b1\\s*\\|\\s*", c(-0.000923, 0.0001534, -6.02, 0.000, -0.0012288, -0.0006172), tol = 1e-5)
  expect_manual_output_match(res, "_nl_1:\\s*_b\\[/b0\\]/20")
  expect_manual_row_approx(res, "^\\s*_nl_1\\s+", c(1.326114, 0.0687589, 19.29, 0.000, 1.191349, 1.460879), tol = 1e-4)

  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_DFR"), 72)
  expect_equal(manual_num(res, "E_DFT"), 74)
  expect_equal(manual_num(res, "E_MSS"), 34429.478, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_RSS"), 1578.5223, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_TSS"), 36008, tolerance = 5e-1)
  expect_equal(manual_num(res, "E_R2"), 0.9562, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2A"), 0.9549, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RMSE"), 4.682299, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_DEV"), 436.4562, tolerance = 5e-4)
})

test_that("nl: manual Danuso lognormal errors lnlsq(0)", {
  # Note: the Stata 19 manual table on p. 13 prints spurious minus signs on RSS
  # for model (6) and A=25.45 (typo for 27.45) for model (6) lnlsq(0). R nls()
  # verifies the exact MLE values below.
  res <- run_manual_example(
    c(
      "clear",
      "input y x",
      "0.04 5",
      "0.06 12",
      "0.08 25",
      "0.1 35",
      "0.15 42",
      "0.2 48",
      "0.25 60",
      "0.3 75",
      "0.5 120",
      "end",
      "gen yinv = 1/y",
      "nl (y = 1/({C=1.8} + {A=25}*exp({B=-0.04}*x)))",
      'display "M6_C=" _b[/C]',
      'display "M6_A=" _b[/A]',
      'display "M6_B=" _b[/B]',
      'display "M6_RSS=" e(rss)',
      'display "M6_DEV=" e(dev)',
      "nl (y = 1/({C=1.8} + {A=25}*exp({B=-0.04}*x))), lnlsq(0)",
      'display "M6L_C=" _b[/C]',
      'display "M6L_A=" _b[/A]',
      'display "M6L_B=" _b[/B]',
      'display "M6L_RSS=" e(rss)',
      'display "M6L_DEV=" e(dev)',
      'display "M6L_LOGT=" e(log_t)',
      'display "M6L_LNLSQ=" e(lnlsq)',
      'display "M6L_GM2=" e(gm_2)',
      "nl (yinv = {C=1.8} + {A=25}*exp({B=-0.04}*x))",
      'display "M7_C=" _b[/C]',
      'display "M7_A=" _b[/A]',
      'display "M7_B=" _b[/B]',
      'display "M7_RSS=" e(rss)',
      'display "M7_DEV=" e(dev)',
      "nl (yinv = {C=1.8} + {A=25}*exp({B=-0.04}*x)), lnlsq(0)",
      'display "M7L_C=" _b[/C]',
      'display "M7L_A=" _b[/A]',
      'display "M7L_B=" _b[/B]',
      'display "M7L_RSS=" e(rss)',
      'display "M7L_DEV=" e(dev)',
      'display "M7L_LOGT=" e(log_t)',
      'display "M7L_LNLSQ=" e(lnlsq)',
      'display "M7L_GM2=" e(gm_2)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Exact ground truth verified via R optim(method="BFGS", reltol=1e-15).
  expect_equal(manual_num(res, "M6_C"), 1.78092670, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "M6_A"), 25.73802368, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M6_B"), -0.03926072, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "M6_RSS"), 0.0016399113, tolerance = 1e-7, scale = 1)
  expect_equal(manual_num(res, "M6_DEV"), -51.952146, tolerance = 1e-4, scale = 1)

  expect_equal(manual_num(res, "M6L_C"), 1.79922305, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "M6L_A"), 27.44651444, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M6L_B"), -0.04050656, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "M6L_RSS"), 0.0014306836, tolerance = 1e-7, scale = 1)
  expect_equal(manual_num(res, "M6L_DEV"), -53.180554, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M6L_LOGT"), 1)
  expect_equal(manual_num(res, "M6L_LNLSQ"), 0)
  expect_equal(manual_num(res, "M6L_GM2"), 0.01979453, tolerance = 1e-6, scale = 1)

  expect_equal(manual_num(res, "M7_C"), 1.78354071, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "M7_A"), 27.16691040, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M7_B"), -0.03980990, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "M7_RSS"), 8.1968768993, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M7_DEV"), 24.699651, tolerance = 1e-4, scale = 1)

  expect_equal(manual_num(res, "M7L_C"), 1.79922305, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "M7L_A"), 27.44651444, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M7L_B"), -0.04050656, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "M7L_RSS"), 3.6513464562, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M7L_DEV"), 17.421736, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "M7L_LOGT"), 1)
  expect_equal(manual_num(res, "M7L_LNLSQ"), 0)
  expect_equal(manual_num(res, "M7L_GM2"), 50.51899728, tolerance = 1e-5, scale = 1)
})

test_that("nl: manual function evaluator program nlces2", {
  res <- run_manual_example(
    c(
      "program nlces2",
      "    version 19",
      "    syntax varlist(min=3 max=3) if, at(name)",
      "    local logout : word 1 of `varlist'",
      "    local capital : word 2 of `varlist'",
      "    local labor : word 3 of `varlist'",
      "    tempname b0 rho delta",
      "    scalar `b0' = `at'[1, 1]",
      "    scalar `rho' = `at'[1, 2]",
      "    scalar `delta' = `at'[1, 3]",
      "    tempvar kterm lterm",
      "    generate double `kterm' = `delta'*`capital'^(-1*`rho') `if'",
      "    generate double `lterm' = (1-`delta')*`labor'^(-1*`rho') `if'",
      "    replace `logout' = `b0' - 1/`rho'*ln(`kterm' + `lterm') `if'",
      "end",
      'use "production.dta", clear',
      "nl ces2 @ lnoutput capital labor, parameters(b0 rho delta) initial(b0 0 rho 1 delta 0.5)",
      'display "FP_TYPE=" e(type)',
      "nl ces2 @ lnoutput capital labor, nparameters(3) initial(b1 0 b2 1 b3 0.5)",
      "matrix myvals = (0, 1, 0.5)",
      "nl ces2 @ lnoutput capital labor, nparameters(3) initial(myvals, copy)",
      "matrix colnames myvals = b1 b2 b3",
      "nl ces2 @ lnoutput capital labor, nparameters(3) initial(myvals)"
    ),
    data = c("production")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "FP_TYPE"), "funcprog")
  expect_manual_row_approx(res, "^\\s*/b0\\s*\\|\\s*", c(3.792143, 0.0996809, 38.04, 0.000, 3.594303, 3.989982), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/rho\\s*\\|\\s*", c(1.386944, 0.4725595, 2.93, 0.004, 0.4490446, 2.324844), tol = 2e-4)
  expect_manual_row_approx(res, "^\\s*/delta\\s*\\|\\s*", c(0.4823479, 0.0519785, 9.28, 0.000, 0.379185, 0.5855109), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b1\\s*\\|\\s*", c(3.792143, 0.0996809, 38.04, 0.000, 3.594303, 3.989982), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b2\\s*\\|\\s*", c(1.386944, 0.4725595, 2.93, 0.004, 0.4490446, 2.324844), tol = 2e-4)
  expect_manual_row_approx(res, "^\\s*/b3\\s*\\|\\s*", c(0.4823479, 0.0519785, 9.28, 0.000, 0.379185, 0.5855109), tol = 1e-4)
})

test_that("nl: R oracle reproduces CES production and constrained auto estimates", {
  prod_df <- as.data.frame(haven::read_dta(manual_data_path("production")))
  fit_ces <- nls(
    lnoutput ~ b0 - log(delta * capital^(-rho) + (1 - delta) * labor^(-rho)) / rho,
    data = prod_df,
    start = list(b0 = 3, delta = 0.5, rho = 1)
  )
  expect_equal(unname(coef(fit_ces)), c(3.792143, 0.4823479, 1.386944), tolerance = 5e-5)
  expect_equal(sum(resid(fit_ces)^2), 29.365806, tolerance = 5e-5)

  auto_df <- as.data.frame(manual_auto_df())
  z0 <- 1 + auto_df$gear_ratio / 20 - auto_df$foreign / 20
  z1 <- auto_df$price + auto_df$weight + auto_df$displacement + auto_df$length
  fit_c <- lm(mpg ~ 0 + z0 + z1, data = auto_df)
  expect_equal(unname(coef(fit_c)), c(26.52229, -0.000923), tolerance = 5e-5)
  expect_equal(sum(resid(fit_c)^2), 1578.5223, tolerance = 5e-4)
})

test_that("nl: substitutable expressions exponential with default and explicit initials", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 20",
      "gen double x = _n",
      "gen double y = round(10*(1 - exp(-0.15*x)) + 0.1*sin(x), 1e-6)",
      "nl (y = {b0}*(1 - exp(-{b1}*x)))",
      'display "E0_B0=" %12.7f _b[/b0]',
      'display "E0_B1=" %12.7f _b[/b1]',
      'display "E0_SE0=" %12.7f _se[/b0]',
      'display "E0_SE1=" %12.7f _se[/b1]',
      'display "E0_RSS=" %12.8f e(rss)',
      "nl (y = {b0=1}*(1 - exp(-{b1=0.25}*x)))",
      'display "E1_B0=" %12.7f _b[/b0]',
      'display "E1_B1=" %12.7f _b[/b1]',
      'display "E1_SE0=" %12.7f _se[/b0]',
      'display "E1_SE1=" %12.7f _se[/b1]',
      'display "E1_RSS=" %12.8f e(rss)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # R nls() oracle: b0=10.0004642, b1=0.1500223, SE=(0.0525085, 0.0020927), RSS=0.10296025.
  expect_equal(manual_num(res, "E0_B0"), 10.0004642, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "E0_B1"), 0.1500223, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "E0_SE0"), 0.0525085, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "E0_SE1"), 0.0020927, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "E0_RSS"), 0.10296025, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "E1_B0"), 10.0004642, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "E1_B1"), 0.1500223, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "E1_SE0"), 0.0525085, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "E1_SE1"), 0.0020927, tolerance = 1e-6, scale = 1)
  expect_equal(manual_num(res, "E1_RSS"), 0.10296025, tolerance = 1e-5, scale = 1)
})

test_that("nl: substitutable expressions linear combination {lc:...}, define(), and reuse", {
  res <- run_manual_example(
    c(
      "clear",
      "input double(x x1 x2 x3)",
      "1 1 0.5 2",
      "2 2 1.0 1",
      "3 3 0.2 3",
      "4 1 1.5 2",
      "5 4 0.8 1",
      "6 2 2.0 4",
      "7 3 1.2 2",
      "8 5 0.4 3",
      "9 1 1.8 1",
      "10 2 0.6 3",
      "11 4 1.1 2",
      "12 3 1.7 4",
      "13 5 0.3 1",
      "14 2 1.4 2",
      "15 1 0.9 3",
      "16 3 1.6 1",
      "17 4 0.7 4",
      "18 5 1.3 2",
      "19 2 0.5 3",
      "20 1 1.9 1",
      "end",
      "gen double y = round(5*(1 - exp(-(0.2*x1 + 0.3*x2 + 0.1*x3))) + 0.05*cos(x), 1e-6)",
      "capture noisily nl (y = {b0=1}*(1 - exp(-{lc: x1 x2 x3, noconstant})))",
      'display "LC_RC=" _rc',
      'display "LC_B0=" %12.7f _b[/b0]',
      'display "LC_RSS=" %12.8f e(rss)',
      "capture noisily nl (y = {b0=1}*(1 - exp(-({b1}*x1 + {b2}*x2 + {b3}*x3))))",
      'display "EXP3P_RC=" _rc',
      'display "EXP3P_B0=" %12.7f _b[/b0]',
      'display "EXP3P_B1=" %12.7f _b[/b1]',
      'display "EXP3P_B2=" %12.7f _b[/b2]',
      'display "EXP3P_B3=" %12.7f _b[/b3]',
      'display "EXP3P_RSS=" %12.8f e(rss)',
      "capture noisily nl (y = {b0=1}*(1 - exp(-{lc:}))), define(lc: x1 x2 x3, noconstant)",
      'display "LCDEF_RC=" _rc',
      'display "LCDEF_B0=" %12.7f _b[/b0]',
      'display "LCDEF_RSS=" %12.8f e(rss)',
      "replace y = round(5*(1 - exp(-(0.2*x1 + 0.3*x2 + 0.1*x3))) + 0.2*x1 + 0.1*x3 + 0.05*cos(x), 1e-6)",
      "capture noisily nl (y = {b0=1}*(1 - exp(-{lc: x1 x2 x3, noconstant})) + {lc:x1}*x1 + {lc:x3}*x3)",
      'display "LCSUB_RC=" _rc',
      'display "LCSUB_RSS=" %12.8f e(rss)',
      "replace y = round(5*(1 - exp(-(0.2*x1 + 0.3*x2 + 0.1*x3))) + (0.2*x1 + 0.3*x2 + 0.1*x3) + 0.05*cos(x), 1e-6)",
      "capture noisily nl (y = {b0=1}*(1 - exp(-{lc: x1 x2 x3, noconstant})) + {lc:})",
      'display "LCALL_RC=" _rc',
      'display "LCALL_RSS=" %12.8f e(rss)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Expanded form {b1}*x1 + {b2}*x2 + {b3}*x3 matches R nls() oracle.
  expect_identical(manual_tag(res, "EXP3P_RC"), "0", info = res$output)
  expect_equal(manual_num(res, "EXP3P_B0"), 5.1286891, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "EXP3P_B1"), 0.1910759, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "EXP3P_B2"), 0.2860342, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "EXP3P_B3"), 0.0959529, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "EXP3P_RSS"), 0.02081033, tolerance = 1e-5, scale = 1)
  # Linear combination shorthand {lc: x1 x2 x3, noconstant}, define(lc:...), and reuse.
  expect_identical(manual_tag(res, "LC_RC"), "0", info = res$output)
  expect_equal(manual_num(res, "LC_B0"), 5.1286891, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "LC_RSS"), 0.02081033, tolerance = 1e-5, scale = 1)
  expect_identical(manual_tag(res, "LCDEF_RC"), "0", info = res$output)
  expect_equal(manual_num(res, "LCDEF_B0"), 5.1286891, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "LCDEF_RSS"), 0.02081033, tolerance = 1e-5, scale = 1)
  expect_identical(manual_tag(res, "LCSUB_RC"), "0", info = res$output)
  expect_equal(manual_num(res, "LCSUB_RSS"), 0.02035200, tolerance = 1e-5, scale = 1)
  expect_identical(manual_tag(res, "LCALL_RC"), "0", info = res$output)
  expect_equal(manual_num(res, "LCALL_RSS"), 0.02098471, tolerance = 1e-5, scale = 1)
})

test_that("nl: exploratory data analysis with ln(x) and sqrt(x) on auto", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rename mpg y",
      "rename weight x",
      "nl (y = {b0} + {b1}*ln(x))",
      'display "LN_B0=" %12.7f _b[/b0]',
      'display "LN_B1=" %12.7f _b[/b1]',
      'display "LN_SE0=" %12.7f _se[/b0]',
      'display "LN_SE1=" %12.7f _se[/b1]',
      'display "LN_RSS=" %12.7f e(rss)',
      'display "LN_R2=" %10.6f e(r2)',
      "nl (y = {b0} + {b1}*sqrt(x))",
      'display "SQ_B0=" %12.7f _b[/b0]',
      'display "SQ_B1=" %12.7f _b[/b1]',
      'display "SQ_SE0=" %12.7f _se[/b0]',
      'display "SQ_SE1=" %12.7f _se[/b1]',
      'display "SQ_RSS=" %12.7f e(rss)',
      'display "SQ_R2=" %10.6f e(r2)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # R lm() oracle for mpg ~ log(weight) and mpg ~ sqrt(weight).
  expect_equal(manual_num(res, "LN_B0"), 163.3443831, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "LN_B1"), -17.8031729, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "LN_SE0"), 11.7089830, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "LN_SE1"), 1.4667148, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "LN_RSS"), 802.1052462, tolerance = 1e-3, scale = 1)
  expect_equal(manual_num(res, "LN_R2"), 0.671734, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "SQ_B0"), 57.2903737, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "SQ_B1"), -0.6605420, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "SQ_SE0"), 3.0406174, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "SQ_SE1"), 0.0553347, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "SQ_RSS"), 820.1927057, tolerance = 1e-3, scale = 1)
  expect_equal(manual_num(res, "SQ_R2"), 0.664331, tolerance = 1e-5, scale = 1)
})

test_that("nl: built-in functions (exp3, log4, gom4)", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 15",
      "gen double x = _n",
      "gen double y = 2 + 5*(0.8^x)",
      "capture noisily nl exp3: y x",
      'display "EXP3_RC=" _rc',
      'display "EXP3_B0=" %10.6f _b[/b0]',
      'display "EXP3_B1=" %10.6f _b[/b1]',
      'display "EXP3_B2=" %10.6f _b[/b2]',
      "capture noisily nl log4: y x",
      'display "LOG4_RC=" _rc',
      "capture noisily nl gom4: y x",
      'display "GOM4_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "EXP3_RC"), "0", info = res$output)
  expect_equal(manual_num(res, "EXP3_B0"), 2, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "EXP3_B1"), 5, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "EXP3_B2"), 0.8, tolerance = 1e-5, scale = 1)
  expect_identical(manual_tag(res, "LOG4_RC"), "0", info = res$output)
  expect_identical(manual_tag(res, "GOM4_RC"), "0", info = res$output)
})

test_that("nl: documented options (noconstant, vce, leave, title, level, weights)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "nl (mpg = {b0} + {b1}*ln(weight)), noconstant",
      'display "NC_TSS=" %10.4f e(tss)',
      'display "NC_DFM=" e(df_m)',
      'display "NC_DFT=" e(df_t)',
      'display "NC_CONSJ=" e(cons_j)',
      "nl (mpg = {b0} + {b1}*ln(weight)), vce(robust)",
      'display "ROB_SE0=" %10.7f _se[/b0]',
      'display "ROB_SE1=" %10.7f _se[/b1]',
      "nl (mpg = {b0} + {b1}*ln(weight)), vce(hc2)",
      'display "HC2_SE0=" %10.7f _se[/b0]',
      'display "HC2_SE1=" %10.7f _se[/b1]',
      "nl (mpg = {b0} + {b1}*ln(weight)), vce(hc3)",
      'display "HC3_SE0=" %10.7f _se[/b0]',
      'display "HC3_SE1=" %10.7f _se[/b1]',
      "nl (mpg = {b0} + {b1}*ln(weight)), title(MyTitle) title2(MySub) level(90)",
      "capture noisily nl (mpg = {b0} + {b1}*ln(weight)), leave",
      "capture confirm variable b0",
      'display "LEAVE_RC=" _rc',
      "capture noisily nl (mpg = {b0} + {b1}*ln(weight)) [aw=weight]",
      'display "AW_RC=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # noconstant must report uncentered ANOVA (TSS=36008, df_m=2, df_t=74, cons_j=0).
  expect_equal(manual_num(res, "NC_TSS"), 36008, tolerance = 1e-2, scale = 1)
  expect_equal(manual_num(res, "NC_DFM"), 2)
  expect_equal(manual_num(res, "NC_DFT"), 74)
  expect_equal(manual_num(res, "NC_CONSJ"), 0)
  # R sandwich SEs on mpg ~ log(weight).
  expect_equal(manual_num(res, "ROB_SE0"), 13.8119720, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "ROB_SE1"), 1.7047302, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "HC2_SE0"), 13.8999723, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "HC2_SE1"), 1.7155608, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "HC3_SE0"), 14.1821140, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "HC3_SE1"), 1.7503525, tolerance = 1e-5, scale = 1)
  expect_manual_output_match(res, "MyTitle")
  expect_manual_output_match(res, "MySub")
  expect_manual_output_match(res, "\\[90% conf\\. interval\\]")
  expect_identical(manual_tag(res, "LEAVE_RC"), "0", info = res$output)
  expect_identical(manual_tag(res, "AW_RC"), "0", info = res$output)
})

test_that("nl: documented error codes (r(480), r(482), r(110)) and missing e() metadata", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "nl (mpg = {b0} + {b1}*ln(weight))",
      'display "E_IC=" e(ic)',
      'display "E_SUMW=" e(sum_w)',
      'display "E_PARAMS=" e(params)',
      'display "E_PROPS=" e(properties)',
      "capture noisily nl (mpg = {b0} + {b1}*ln(weight)), lnlsq(100)",
      'display "RC_482=" _rc',
      "capture noisily nl (mpg = {b0} + 1/{b1})",
      'display "RC_480=" _rc',
      "gen double b0 = 1",
      "capture noisily nl (mpg = {b0} + {b1}*ln(weight)), leave",
      'display "RC_110=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "RC_482"), "482", info = res$output)
  expect_identical(manual_tag(res, "RC_480"), "480", info = res$output)
  expect_identical(manual_tag(res, "RC_110"), "110", info = res$output)
  expect_true(is.finite(manual_num(res, "E_IC")) && manual_num(res, "E_IC") >= 1)
  expect_equal(manual_num(res, "E_SUMW"), 74)
  expect_identical(manual_tag(res, "E_PARAMS"), "b0 b1")
  expect_identical(manual_tag(res, "E_PROPS"), "b V")
})
