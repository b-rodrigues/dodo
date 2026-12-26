# Stata 19 Base Reference Manual — nlpostestimation
# https://www.stata.com/manuals/rnlpostestimation.pdf
#
# Covers every runnable offline example command line in the manual:
#   Example 1 — Basic usage of predict and margins (auto.dta, pp. 5–6):
#     use "auto.dta", clear
#     nl (mpg = {b0} + {b1}*weight^{gamma=-.5}), variables(weight) nolog
#     predict mpghat
#     scatter mpg weight || line mpghat weight, sort
#     margins, eyex(weight) at(weight = 3000)
#   Example 2 — Predictions from named expressions (auto.dta, pp. 6–7):
#     logit foreign price mpg length
#     predict p_logit
#     predict xb_logit, xb
#     nl (foreign = 1/(1 + exp(-{lp: price mpg length})))
#     predict p_nl
#     predict xb_nl, parameters(lp)

test_that("nlpostestimation Ex 1: nl fit, predict, scatter, and margins (auto.dta, pp. 5–6)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "nl (mpg = {b0} + {b1}*weight^{gamma=-.5}), variables(weight) nolog",
      'display "E_N=" e(N)',
      'display "E_MSS=" e(mss)',
      'display "E_RSS=" e(rss)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_DEV=" e(dev)',
      "matrix eb = e(b)",
      'display "B0=" eb[1,1]',
      'display "B1=" eb[1,2]',
      'display "GAMMA=" eb[1,3]',
      "matrix eV = e(V)",
      'display "SE_B0=" sqrt(eV[1,1])',
      'display "SE_B1=" sqrt(eV[2,2])',
      'display "SE_GAMMA=" sqrt(eV[3,3])',
      "predict mpghat",
      "count if !missing(mpghat)",
      'display "MPGHAT_N=" r(N)',
      "gen double mpghat_chk = abs(mpghat - (eb[1,1] + eb[1,2]*weight^eb[1,3]))",
      "quietly summarize mpghat_chk",
      'display "MPGHAT_MAXDIFF=" r(max)',
      "scatter mpg weight || line mpghat weight, sort",
      "graph export nl_fit.svg, replace",
      "margins, eyex(weight) at(weight = 3000)",
      "matrix mrt = r(table)",
      'display "MRT_B=" mrt[1,1]',
      'display "MRT_SE=" mrt[2,1]',
      'display "MRT_Z=" mrt[3,1]',
      'display "MRT_P=" mrt[4,1]',
      'display "MRT_LL=" mrt[5,1]',
      'display "MRT_UL=" mrt[6,1]'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # nl ANOVA header and rows (p. 5)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "^\\s*Model\\s*\\|\\s*", c(1646.4376, 2, 823.218805), tol = c(5e-5, 0, 5e-7), label = "nl Model")
  expect_manual_row_approx(res, "^\\s*Residual\\s*\\|\\s*", c(797.02185, 71, 11.2256599), tol = c(5e-6, 0, 5e-8), label = "nl Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s*\\|\\s*", c(2443.4595, 73, 33.4720474), tol = c(5e-5, 0, 5e-8), label = "nl Total")
  expect_manual_row_approx(res, "^.*(?<!Adj\\s)R-squared\\s*=\\s*", c(0.6738), tol = 5e-5, label = "R-squared")
  expect_manual_row_approx(res, "^.*Adj\\s+R-squared\\s*=\\s*", c(0.6646), tol = 5e-5, label = "Adj R-squared")
  expect_manual_row_approx(res, "^.*Root\\s+MSE\\s*=\\s*", c(3.350472), tol = 5e-7, label = "Root MSE")
  expect_manual_row_approx(res, "^.*Res\\.\\s+dev\\.\\s*=\\s*", c(385.8874), tol = 5e-5, label = "Res. dev.")

  # nl coefficient table (p. 5) — tight tolerances matching printed digits
  expect_manual_row_approx(
    res, "^\\s*/b0\\s*\\|\\s*",
    c(-18.17687, 60.62086, -0.30, 0.765, -139.0514, 102.6977),
    tol = c(5e-6, 5e-6, 5e-3, 5e-4, 5e-5, 5e-5),
    label = "/b0"
  )
  expect_manual_row_approx(
    res, "^\\s*/b1\\s*\\|\\s*",
    c(1377.163, 5291.956, 0.26, 0.795, -9174.697, 11929.02),
    tol = c(5e-4, 5e-4, 5e-3, 5e-4, 5e-4, 5e-3),
    label = "/b1"
  )
  expect_manual_row_approx(
    res, "^\\s*/gamma\\s*\\|\\s*",
    c(-0.4460793, 0.6763682, -0.66, 0.512, -1.794719, 0.9025606),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-7, 5e-8),
    label = "/gamma"
  )
  expect_manual_output_match(res, "Note:\\s+Parameter\\s+b0\\s+is\\s+used\\s+as\\s+a\\s+constant\\s+term\\s+during\\s+estimation\\.")

  # Stored e() scalars and matrices from nl
  expect_equal(manual_num(res, "E_N"), 74)
  expect_equal(manual_num(res, "E_MSS"), 1646.4376, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RSS"), 797.02185, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_DFR"), 71)
  expect_equal(manual_num(res, "E_R2"), 0.6738, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_R2A"), 0.6646, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_RMSE"), 3.350472, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_DEV"), 385.8874, tolerance = 5e-5)
  expect_equal(manual_num(res, "B0"), -18.17687, tolerance = 5e-6)
  expect_equal(manual_num(res, "B1"), 1377.163, tolerance = 5e-4)
  expect_equal(manual_num(res, "GAMMA"), -0.4460793, tolerance = 5e-8)
  expect_equal(manual_num(res, "SE_B0"), 60.62086, tolerance = 5e-6)
  expect_equal(manual_num(res, "SE_B1"), 5291.956, tolerance = 5e-4)
  expect_equal(manual_num(res, "SE_GAMMA"), 0.6763682, tolerance = 5e-8)

  # predict mpghat (p. 5)
  expect_manual_output_match(res, "\\(option yhat assumed; fitted values\\)")
  expect_equal(manual_num(res, "MPGHAT_N"), 74)
  expect_equal(manual_num(res, "MPGHAT_MAXDIFF"), 0, tolerance = 1e-6)

  # scatter mpg weight || line mpghat weight, sort (p. 5)
  expect_manual_plot_saved(res, "nl_fit.svg")

  # margins, eyex(weight) at(weight = 3000) (p. 6)
  expect_manual_output_match(res, "Conditional\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "Model\\s+VCE:\\s+GNR")
  expect_manual_output_match(res, "Expression:\\s+Fitted\\s+values,\\s+predict\\(\\)")
  expect_manual_output_match(res, "ey/ex\\s+wrt:\\s+weight")
  expect_manual_output_match(res, "At:\\s+weight\\s+=\\s+3000")
  expect_manual_output_match(res, "Delta-method")
  expect_manual_row_approx(
    res, "^\\s*weight\\s*\\|\\s*",
    c(-0.8408143, 0.0804327, -10.45, 0.000, -0.9984596, -0.683169),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-7),
    label = "margins ey/ex weight"
  )

  # Stored r(table) from margins (p. 6)
  expect_equal(manual_num(res, "MRT_B"), -0.8408143, tolerance = 5e-8)
  expect_equal(manual_num(res, "MRT_SE"), 0.0804327, tolerance = 5e-8)
  expect_equal(manual_num(res, "MRT_Z"), -10.45, tolerance = 5e-3)
  expect_equal(manual_num(res, "MRT_P"), 0.000, tolerance = 5e-4)
  expect_equal(manual_num(res, "MRT_LL"), -0.9984596, tolerance = 5e-8)
  expect_equal(manual_num(res, "MRT_UL"), -0.683169, tolerance = 5e-7)
})

test_that("nlpostestimation Ex 2a: logit comparison and predict pr / xb (auto.dta, pp. 6–7)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "logit foreign price mpg length",
      'display "L_N=" e(N)',
      'display "L_LL=" e(ll)',
      'display "L_CHI2=" e(chi2)',
      'display "L_R2P=" e(r2_p)',
      "predict p_logit",
      "predict xb_logit, xb",
      "count if !missing(p_logit)",
      'display "PL_N=" r(N)',
      "count if !missing(xb_logit)",
      'display "XBL_N=" r(N)',
      "gen double logit_chk = abs(p_logit - 1/(1 + exp(-xb_logit)))",
      "quietly summarize logit_chk",
      'display "LOGIT_MAXDIFF=" r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # logit header and coefficient table (p. 6)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "LR\\s+chi2\\(3\\)\\s*=\\s*", c(43.15), tol = 5e-3, label = "LR chi2(3)")
  expect_manual_row_approx(res, "Prob\\s+>\\s+chi2\\s*=\\s*", c(0.0000), tol = 5e-5, label = "Prob > chi2")
  expect_manual_row_approx(res, "Log\\s+likelihood\\s*=\\s*", c(-23.460253), tol = 5e-7, label = "Log likelihood")
  expect_manual_row_approx(res, "^.*Pseudo\\s+R2\\s*=\\s*", c(0.4790), tol = 5e-5, label = "Pseudo R2")

  expect_manual_row_approx(
    res, "^\\s*price\\s+",
    c(0.0005602, 0.0001889, 2.97, 0.003, 0.0001899, 0.0009306),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "logit price"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg\\s+",
    c(-0.0606663, 0.0854276, -0.71, 0.478, -0.2281012, 0.1067687),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "logit mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s+",
    c(-0.1718435, 0.0538215, -3.19, 0.001, -0.2773316, -0.0663553),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "logit length"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(27.7666, 9.860407, 2.82, 0.005, 8.440557, 47.09264),
    tol = c(5e-5, 5e-7, 5e-3, 5e-4, 5e-7, 5e-6),
    label = "logit _cons"
  )

  expect_equal(manual_num(res, "L_N"), 74)
  expect_equal(manual_num(res, "L_LL"), -23.460253, tolerance = 5e-7)
  expect_equal(manual_num(res, "L_CHI2"), 43.15, tolerance = 5e-3)
  expect_equal(manual_num(res, "L_R2P"), 0.4790, tolerance = 5e-5)

  # predict p_logit and predict xb_logit, xb (p. 7)
  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(foreign\\)\\)")
  expect_equal(manual_num(res, "PL_N"), 74)
  expect_equal(manual_num(res, "XBL_N"), 74)
  expect_equal(manual_num(res, "LOGIT_MAXDIFF"), 0, tolerance = 1e-6)
})

test_that("nlpostestimation Ex 2b: nl named linear combination and predict, parameters(lp) (auto.dta, p. 7)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "nl (foreign = 1/(1 + exp(-{lp: price mpg length})))",
      'display "NL2_N=" e(N)',
      'display "NL2_MSS=" e(mss)',
      'display "NL2_RSS=" e(rss)',
      'display "NL2_DFM=" e(df_m)',
      'display "NL2_DFR=" e(df_r)',
      'display "NL2_R2=" e(r2)',
      'display "NL2_R2A=" e(r2_a)',
      'display "NL2_RMSE=" e(rmse)',
      'display "NL2_DEV=" e(dev)',
      "predict p_nl",
      "predict xb_nl, parameters(lp)",
      "count if !missing(p_nl)",
      'display "PNL_N=" r(N)',
      "count if !missing(xb_nl)",
      'display "XBNL_N=" r(N)',
      "gen double nl2_chk = abs(p_nl - 1/(1 + exp(-xb_nl)))",
      "quietly summarize nl2_chk",
      'display "NL2_MAXDIFF=" r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Iteration log (p. 7)
  expect_manual_row_approx(res, "Iteration\\s+0:\\s+Residual\\s+SS\\s*=\\s*", c(18.5), tol = 5e-2, label = "iter 0 RSS")
  expect_manual_row_approx(res, "Iteration\\s+8:\\s+Residual\\s+SS\\s*=\\s*", c(7.6142843), tol = 5e-8, label = "iter 8 RSS")

  # ANOVA table (p. 7)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "^\\s*Model\\s*\\|\\s*", c(7.8451752, 3, 2.61505839), tol = c(5e-8, 0, 5e-9), label = "nl2 Model")
  expect_manual_row_approx(res, "^\\s*Residual\\s*\\|\\s*", c(7.6142843, 70, 0.10877549), tol = c(5e-8, 0, 5e-9), label = "nl2 Residual")
  expect_manual_row_approx(res, "^\\s*Total\\s*\\|\\s*", c(15.459459, 73, 0.211773417), tol = c(5e-7, 0, 5e-10), label = "nl2 Total")
  expect_manual_row_approx(res, "^.*(?<!Adj\\s)R-squared\\s*=\\s*", c(0.5075), tol = 5e-5, label = "nl2 R-squared")
  expect_manual_row_approx(res, "^.*Adj\\s+R-squared\\s*=\\s*", c(0.4864), tol = 5e-5, label = "nl2 Adj R-squared")
  expect_manual_row_approx(res, "^.*Root\\s+MSE\\s*=\\s*", c(0.3298113), tol = 5e-8, label = "nl2 Root MSE")
  expect_manual_row_approx(res, "^.*Res\\.\\s+dev\\.\\s*=\\s*", c(41.72401), tol = 5e-6, label = "nl2 Res. dev.")

  # Coefficient table (p. 7)
  expect_manual_row_approx(
    res, "^\\s*price\\s*\\|\\s*",
    c(0.0006768, 0.0002826, 2.39, 0.019, 0.0001131, 0.0012405),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "nl2 price"
  )
  expect_manual_row_approx(
    res, "^\\s*mpg\\s*\\|\\s*",
    c(-0.0703169, 0.0704894, -1.00, 0.322, -0.2109036, 0.0702698),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-8),
    label = "nl2 mpg"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s*\\|\\s*",
    c(-0.2241772, 0.0912304, -2.46, 0.016, -0.4061305, -0.042224),
    tol = c(5e-8, 5e-8, 5e-3, 5e-4, 5e-8, 5e-7),
    label = "nl2 length"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s*\\|\\s*",
    c(36.6067, 15.28359, 2.40, 0.019, 6.124531, 67.08886),
    tol = c(5e-5, 5e-6, 5e-3, 5e-4, 5e-7, 5e-6),
    label = "nl2 _cons"
  )
  expect_manual_output_match(res, "Note:\\s+Parameter\\s+_cons\\s+is\\s+used\\s+as\\s+a\\s+constant\\s+term\\s+during\\s+estimation\\.")

  # predict p_nl and predict xb_nl, parameters(lp) (p. 7)
  expect_manual_output_match(res, "\\(option yhat assumed; fitted values\\)")
  expect_equal(manual_num(res, "PNL_N"), 74)
  expect_equal(manual_num(res, "XBNL_N"), 74)
  expect_equal(manual_num(res, "NL2_MAXDIFF"), 0, tolerance = 1e-6)
})
