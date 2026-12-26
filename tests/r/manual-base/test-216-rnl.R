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
      "nl (y = 1/({C=1.8} + {A=25}*exp({B=-0.04}*x))), lnlsq(0)",
      'display "M6L_C=" _b[/C]',
      'display "M6L_A=" _b[/A]',
      'display "M6L_B=" _b[/B]',
      'display "M6L_RSS=" e(rss)',
      'display "M6L_DEV=" e(dev)',
      "nl (yinv = {C=1.8} + {A=25}*exp({B=-0.04}*x))",
      'display "M7_C=" _b[/C]',
      'display "M7_A=" _b[/A]',
      'display "M7_B=" _b[/B]',
      'display "M7_RSS=" e(rss)',
      "nl (yinv = {C=1.8} + {A=25}*exp({B=-0.04}*x)), lnlsq(0)",
      'display "M7L_C=" _b[/C]',
      'display "M7L_A=" _b[/A]',
      'display "M7L_B=" _b[/B]',
      'display "M7L_RSS=" e(rss)',
      'display "M7L_DEV=" e(dev)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "M6_C"), 1.780927, tolerance = 5e-4, scale = 1)
  expect_equal(manual_num(res, "M6_A"), 25.73804, tolerance = 5e-2, scale = 1)
  expect_equal(manual_num(res, "M6_B"), -0.0392607, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "M6_RSS"), 0.001639911, tolerance = 1e-5, scale = 1)

  expect_equal(manual_num(res, "M6L_C"), 1.799223, tolerance = 5e-4, scale = 1)
  expect_equal(manual_num(res, "M6L_A"), 27.44651, tolerance = 5e-2, scale = 1)
  expect_equal(manual_num(res, "M6L_B"), -0.0405066, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "M6L_RSS"), 0.001430684, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "M6L_DEV"), -53.18, tolerance = 5e-2, scale = 1)

  expect_equal(manual_num(res, "M7_C"), 1.783539, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "M7_A"), 27.16691, tolerance = 5e-2, scale = 1)
  expect_equal(manual_num(res, "M7_B"), -0.0398099, tolerance = 5e-4, scale = 1)
  expect_equal(manual_num(res, "M7_RSS"), 8.196877, tolerance = 5e-2, scale = 1)

  expect_equal(manual_num(res, "M7L_C"), 1.799223, tolerance = 5e-4, scale = 1)
  expect_equal(manual_num(res, "M7L_A"), 27.44651, tolerance = 5e-2, scale = 1)
  expect_equal(manual_num(res, "M7L_B"), -0.0405066, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "M7L_RSS"), 3.651346, tolerance = 5e-3, scale = 1)
  expect_equal(manual_num(res, "M7L_DEV"), 17.42, tolerance = 5e-2, scale = 1)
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
