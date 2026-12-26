# Stata 19 Base Reference Manual — gmm
# https://www.stata.com/manuals/rgmm.pdf
#
# Examples covered:
#   Example 1: OLS regression (+ regress comparison, linear combination,
#              factor-variable + regress comparison, replay/coeflegend, from())
#   Example 2: Instrumental-variables regression (2SLS)
#   Example 3: Two-step linear GMM estimator (+ igmm, winitial(identity))
#   Example 4: Means of linear combinations of factor variables (regress, margins,
#              coeflegend, mean mean0, multi-eq simultaneous GMM)
#   Example 5: Predicting treatment effects after estimation (margins)
#   Example 6: Exponential (Poisson) regression
#   Example 7: Comparison of GMM and maximum likelihood (probit)
#   Example 8: Exponential regression with endogenous regressors
#   Example 9: Derivatives for a single-equation model
#   Example 10: Derivatives with a linear combination
#   Example 11: Panel Poisson with strictly exogenous regressors
#   Example 12: Panel Poisson using matrix score (+ subset refit y:x1 y:x3)
#   Example 13: Panel Poisson with predetermined regressors
#   Example 14: Panel Poisson with endogenous regressors
#   Example 15: Fitting a Euler equation (time-series F./L., HAC NW 4)
#   Example 16: 3SLS estimation (multi-eq system, klein)
#   Example 17: Arellano-Bond estimator (xtinstruments, winitial(xt D))
#   Example 18: Two-step Arellano-Bond estimator
#   Example 19: Arellano-Bond estimator with constant term (with & without deriv())
#   Example 20: Arellano-Bover/Blundell-Bond estimator (winitial(xt LD))
#   Example 21: Moment-evaluator derivatives (with & without hasderivatives)
#   Example 22: Moment-evaluator linear-form derivatives (haslfderivatives)
#   Example 23: Panel Poisson with derivatives and frequency weights (+ expand fw)
#   Stored results e() and R oracle checks
#
# Note: 8 ellipsis/placeholder snippets in Technical notes (lines 1559, 1790,
# 1800, 1803, 1810, 1813, 2544, 2812 of rgmm.txt) are syntax illustrations
# rather than standalone runnable commands and are intentionally excluded.

test_that("gmm: manual example 1 OLS regression moment conditions and regress comparison", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (mpg - {b1}*weight - {b2}*length - {b0}), instruments(weight length)",
      "regress mpg weight length, vce(robust)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "GMM estimation")
  expect_manual_output_match(res, "Number of parameters =\\s+3")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+3")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+74")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")
  # R exact analytic HC0 gives SEs 0.0019472, 0.0677532, 7.5060209 and CIs
  # [-0.0076679, -0.0000351], [-0.2123872, 0.0532003], [33.1733426, 62.5964040]
  # (differing from Stata manual's numerical Jacobian by <= 3e-5 on _cons SE).
  expect_manual_output_match(res, "/b1\\s+-\\s*\\.0038515\\s+\\.0019472\\s+-1\\.98\\s+0\\.048\\s+-\\s*\\.007667[89]\\s+-\\s*\\.0000351")
  expect_manual_output_match(res, "/b2\\s+-\\s*\\.0795935\\s+\\.06775(?:28|32)\\s+-1\\.17\\s+0\\.240\\s+-\\s*\\.21238(?:66|72)\\s+\\.053(?:1996|2003)")
  expect_manual_output_match(res, "/b0\\s+47\\.88487\\s+7\\.50(?:599|6021)\\s+6\\.38\\s+0\\.000\\s+33\\.173(?:4|34)\\s+62\\.596(?:34|4)")
  expect_manual_output_match(res, "Instruments for equation 1: weight length _cons")

  # regress mpg weight length, vce(robust) (R oracle HC1: SE = sqrt(74/71) * HC0)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0038515, 0.0019879, -1.94), tol = 1e-4, label = "reg_weight")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-0.0795935, 0.0691697, -1.15), tol = 1e-4, label = "reg_length")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(47.88487, 7.662958, 6.25), tol = 1e-3, label = "reg_cons")
})

test_that("gmm: manual example 2 instrumental-variables regression", {
  res <- run_manual_example(
    c(
      'use "hsng2.dta", clear',
      "gmm (rent - {xb:hsngval pcturban _cons}), instruments(pcturban faminc reg2-reg4) vce(unadjusted) onestep"
    ),
    data = "hsng2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of parameters =\\s+3")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+6")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+50")
  expect_manual_output_match(res, "hsngval\\s+\\.0022398\\s+\\.0003284\\s+6\\.82\\s+0\\.000\\s+\\.0015961\\s+\\.0028836")
  # R exact 2SLS CI for pcturban is [-0.5040530, 0.6670850] (1e-7 rounding).
  expect_manual_output_match(res, "pcturban\\s+\\.081516\\s+\\.2987652\\s+0\\.27\\s+0\\.785\\s+-\\s*\\.5040531?\\s+\\.6670851?")
  expect_manual_output_match(res, "_cons\\s+120\\.7065\\s+15\\.22839\\s+7\\.93\\s+0\\.000\\s+90\\.85942\\s+150\\.5536")
  expect_manual_output_match(res, "Instruments for equation 1: pcturban faminc reg2 reg3 reg4 _cons")
})

test_that("gmm: R oracle confirms OLS and 2SLS coefficient equivalence", {
  a <- as.data.frame(manual_auto_df())
  fit_ols <- lm(mpg ~ weight + length, data = a)
  expect_equal(unname(coef(fit_ols)[c("weight", "length", "(Intercept)")]),
               c(-0.0038515, -0.0795935, 47.88487), tolerance = 5e-5)

  h <- as.data.frame(haven::read_dta(manual_data_path("hsng2")))
  expect_equal(nrow(h), 50)
  y <- as.numeric(h$rent)
  X <- cbind(hsngval = as.numeric(h$hsngval),
             pcturban = as.numeric(h$pcturban),
             `_cons` = 1)
  Z <- cbind(pcturban = as.numeric(h$pcturban),
             faminc = as.numeric(h$faminc),
             reg2 = as.numeric(h$reg2),
             reg3 = as.numeric(h$reg3),
             reg4 = as.numeric(h$reg4),
             `_cons` = 1)
  PzX <- Z %*% solve(crossprod(Z), crossprod(Z, X))
  beta_2sls <- solve(crossprod(X, PzX), crossprod(PzX, y))
  expect_equal(as.numeric(beta_2sls),
               c(0.0022398, 0.081516, 120.7065), tolerance = 5e-4)
})

test_that("gmm: manual example 1 linear-combination syntax and e() stored results", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (mpg - {xb: weight length _cons}), instruments(weight length)",
      'display "EST=" e(estimator)',
      'display "CMD=" e(cmd)',
      'display "N=" e(N)',
      'display "K=" e(k)',
      'display "M=" e(n_moments)',
      'display "TYPE=" e(type)',
      'display "WINIT=" e(winit)',
      'display "WMAT=" e(wmatrix)',
      'display "CONV=" e(converged)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0038515, 0.0019472, -1.98, 0.048, -0.0076678, -0.0000351), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-0.0795935, 0.0677528, -1.17, 0.240, -0.2123866, 0.0531996), tol = 5e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(47.88487, 7.50599, 6.38, 0.000, 33.1734, 62.59634), tol = 1e-4)
  # e() stored results
  expect_identical(manual_tag(res, "EST"), "twostep")
  expect_identical(manual_tag(res, "CMD"), "gmm")
  expect_equal(manual_num(res, "N"), 74)
  expect_equal(manual_num(res, "K"), 3)
  expect_equal(manual_num(res, "M"), 3)
  expect_equal(manual_num(res, "TYPE"), 1)
  expect_equal(manual_num(res, "CONV"), 1)
})

test_that("gmm: manual example 1 replay and coeflegend", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (mpg - {xb: weight length _cons}), instruments(weight length)",
      "gmm",
      "gmm, coeflegend"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Legend")
  expect_manual_output_match(res, "_b\\[weight\\]|_b\\[xb:weight\\]")
  expect_manual_output_match(res, "_b\\[length\\]|_b\\[xb:length\\]")
  expect_manual_output_match(res, "_b\\[_cons\\]|_b\\[xb:_cons\\]")
})

test_that("gmm: manual example 1 factor-variable syntax and regress comparison", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg i.foreign i.foreign#c.weight, vce(robust)",
      "gmm (mpg - {xb:i.foreign i.foreign#c.weight _cons}), instruments(i.foreign i.foreign#c.weight)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+4")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+4")
  expect_manual_output_match(res, "1\\.foreign|Foreign")
  # R oracle HC1 (regress) and HC0 (gmm) for mpg ~ i.foreign * c.weight
  expect_manual_row_approx(res, "^\\s*1\\.foreign|Foreign\\s+", c(9.271333, 4.969406), tol = 1e-3, label = "reg_foreign")
  expect_manual_row_approx(res, "^\\s*1\\.foreign|Foreign\\s+", c(9.271333, 4.833232), tol = 1e-3, label = "gmm_foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(39.64696, 1.773467), tol = 1e-3, label = "gmm_cons")
})

test_that("gmm: manual example 1 initial values in braces and from()", {
  res_brace <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (mpg - {b1=0}*weight - {b2=0}*length - {b0=40}), instruments(weight length)"
    )
  )
  on.exit(unlink(res_brace$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_brace$status, 0L, info = res_brace$output)
  expect_manual_row_approx(res_brace, "^\\s*/b1\\s+", c(-0.0038515, 0.0019472, -1.98, 0.048, -0.0076678, -0.0000351), tol = 5e-5)
  expect_manual_row_approx(res_brace, "^\\s*/b2\\s+", c(-0.0795935, 0.0677528, -1.17, 0.240, -0.2123866, 0.0531996), tol = 5e-5)
  expect_manual_row_approx(res_brace, "^\\s*/b0\\s+", c(47.88487, 7.50599, 6.38, 0.000, 33.1734, 62.59634), tol = 1e-4)

  res_from <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "matrix init = (0, 0, 40)",
      "gmm (mpg - {b1}*weight - {b2}*length - {b0}), instruments(weight length) from(init)"
    )
  )
  on.exit(unlink(res_from$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res_from$status, 0L, info = res_from$output)
  expect_manual_row_approx(res_from, "^\\s*/b1\\s+", c(-0.0038515, 0.0019472), tol = 5e-5)
  expect_manual_row_approx(res_from, "^\\s*/b0\\s+", c(47.88487, 7.50599), tol = 1e-4)
})

test_that("gmm: manual example 3 two-step linear GMM estimator", {
  res <- run_manual_example(
    c(
      'use "hsng2.dta", clear',
      "gmm (rent - {xb:hsngval pcturban _cons}), instruments(pcturban faminc reg2-reg4)",
      'display "EST2=" e(estimator)',
      'display "M2=" e(n_moments)',
      'display "JDF2=" e(J_df)'
    ),
    data = "hsng2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+3")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+6")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+50")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")
  expect_manual_row_approx(res, "^\\s*hsngval\\s+", c(0.0014643, 0.0004473, 3.27, 0.001, 0.0005877, 0.002341), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*pcturban\\s+", c(0.7615482, 0.2895105, 2.63, 0.009, 0.1941181, 1.328978), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(112.1227, 10.80234, 10.38, 0.000, 90.95052, 133.2949), tol = 1e-4)
  expect_manual_output_match(res, "Instruments for equation 1: pcturban faminc reg2 reg3 reg4 _cons")
  expect_identical(manual_tag(res, "EST2"), "twostep")
  expect_equal(manual_num(res, "M2"), 6)
  expect_equal(manual_num(res, "JDF2"), 3)
})

test_that("gmm: manual example 3 winitial(identity) option", {
  res <- run_manual_example(
    c(
      'use "hsng2.dta", clear',
      "gmm (rent - {xb:hsngval pcturban _cons}), instruments(pcturban faminc reg2-reg4) wmatrix(robust) winitial(identity)",
      'display "WINIT_ID=" e(winit)'
    ),
    data = "hsng2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Initial weight matrix: Identity")
  expect_identical(manual_tag(res, "WINIT_ID"), "identity")
  # R oracle (QR-whitened exact two-step GMM from W0 = I)
  expect_manual_row_approx(res, "^\\s*hsngval\\s+", c(0.0013730, 0.0004257), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*pcturban\\s+", c(0.6793222, 0.3025295), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(122.1067, 11.46205), tol = 1e-3)
})

test_that("gmm: manual example 3 iterative GMM (igmm)", {
  res <- run_manual_example(
    c(
      'use "hsng2.dta", clear',
      "gmm (rent - {xb:hsngval pcturban _cons}), instruments(pcturban faminc reg2-reg4) igmm",
      'display "EST_IGMM=" e(estimator)',
      'display "IC_IGMM=" e(ic)',
      'display "CONV_IGMM=" e(converged)',
      'display "IGMM_B1=" _b[hsngval]',
      'display "IGMM_B2=" _b[pcturban]',
      'display "IGMM_B0=" _b[_cons]'
    ),
    data = "hsng2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "EST_IGMM"), "igmm")
  expect_equal(manual_num(res, "CONV_IGMM"), 1)
  expect_true(!is.na(manual_num(res, "IC_IGMM")) && manual_num(res, "IC_IGMM") >= 1)
  # R oracle check for iterative GMM on hsng2
  h <- as.data.frame(haven::read_dta(manual_data_path("hsng2")))
  y <- as.numeric(h$rent)
  X <- cbind(as.numeric(h$hsngval), as.numeric(h$pcturban), 1)
  Z <- cbind(as.numeric(h$pcturban), as.numeric(h$faminc), as.numeric(h$reg2),
             as.numeric(h$reg3), as.numeric(h$reg4), 1)
  n <- nrow(h)
  W <- solve(crossprod(Z) / n)
  G <- crossprod(Z, X) / n
  Zy <- crossprod(Z, y) / n
  b <- as.numeric(solve(crossprod(G, W %*% G), crossprod(G, W %*% Zy)))
  for (iter in seq_len(200)) {
    u <- as.numeric(y - X %*% b)
    W <- solve(crossprod(Z * u) / n)
    b_new <- as.numeric(solve(crossprod(G, W %*% G), crossprod(G, W %*% Zy)))
    if (max(abs(b_new - b)) < 1e-10) { b <- b_new; break }
    b <- b_new
  }
  expect_equal(manual_num(res, "IGMM_B1"), b[1], tolerance = 1e-5)
  expect_equal(manual_num(res, "IGMM_B2"), b[2], tolerance = 1e-5)
  expect_equal(manual_num(res, "IGMM_B0"), b[3], tolerance = 1e-4)
})

test_that("gmm: manual example 4 regress and margins unconditional baseline", {
  res <- run_manual_example(
    c(
      'use "cattaneo2.dta", clear',
      "regress bweight ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1), noconstant vce(robust)",
      "margins i.mbsmoke, vce(unconditional)"
    ),
    data = "cattaneo2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Linear regression\\s+Number of obs\\s*=\\s*4,642")
  expect_manual_row_approx(res, "^\\s*Nonsmoker\\s+", c(3073.201, 48.68899, 63.12, 0.000, 2977.748, 3168.655), tol = 1e-3, label = "reg_nonsmoker")
  expect_manual_row_approx(res, "^\\s*Smoker\\s+", c(3217.973, 93.637, 34.37, 0.000, 3034.4, 3401.546), tol = 1e-3, label = "reg_smoker")
  expect_manual_row_approx(res, "^\\s*(?:Nonsmoker|Nonsmoker#c\\.mage)\\s+", c(9.737189, 1.825552, 5.33, 0.000, 6.158237, 13.31614), tol = 1e-3, label = "reg_nonsmoker_mage")
  expect_manual_row_approx(res, "^\\s*(?:Smoker|Smoker#c\\.mage)\\s+", c(-4.962403, 3.852613, -1.29, 0.198, -12.51536, 2.590552), tol = 1e-3, label = "reg_smoker_mage")
  expect_manual_row_approx(res, "^\\s*(?:Yes|Nonsmoker#Yes)\\s+", c(95.11727, 26.82039, 3.55, 0.000, 42.53654, 147.698), tol = 1e-3, label = "reg_nonsmoker_pren")
  expect_manual_row_approx(res, "^\\s*Smoker#Yes\\s+", c(64.61752, 39.72317, 1.63, 0.104, -13.25879, 142.4938), tol = 1e-3, label = "reg_smoker_pren")
  # margins after regress
  expect_manual_row_approx(res, "^\\s*Nonsmoker\\s+", c(3407.506, 9.346894, 364.56, 0.000, 3389.181, 3425.83), tol = 1e-3, label = "marg_nonsmoker")
  expect_manual_row_approx(res, "^\\s*Smoker\\s+", c(3138.23, 21.20463, 148.00, 0.000, 3096.659, 3179.801), tol = 1e-3, label = "marg_smoker")
})

test_that("gmm: manual example 4 single-equation factor variables, coeflegend, and naive mean", {
  res <- run_manual_example(
    c(
      'use "cattaneo2.dta", clear',
      "gmm (eq1: bweight - {xb:ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1)}), instruments(eq1: ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1), noconstant) coeflegend onestep",
      "generate mean0 = _b[xb:0.mbsmoke] + _b[xb:0.mbsmoke#c.mage]*mage + _b[xb:0.mbsmoke#1.prenatal1]*prenatal1",
      "mean mean0"
    ),
    data = "cattaneo2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+6")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+6")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+4,642")
  expect_manual_output_match(res, "_b\\[0bn\\.mbsmoke\\]")
  expect_manual_output_match(res, "_b\\[1\\.mbsmoke\\]")
  expect_manual_output_match(res, "_b\\[0bn\\.mbsmoke#c\\.mage\\]")
  expect_manual_output_match(res, "_b\\[1\\.mbsmoke#c\\.mage\\]")
  expect_manual_output_match(res, "_b\\[0bn\\.mbsmoke#1\\.prenatal1\\]")
  expect_manual_output_match(res, "_b\\[1\\.mbsmoke#1\\.prenatal1\\]")
  expect_manual_row_approx(res, "^\\s*mean0\\s+", c(3407.506, 1.085503, 3405.378, 3409.634), tol = 1e-3, label = "mean0")
})

test_that("gmm: manual example 4 factor-variable coefficients in multiple residual functions", {
  res <- run_manual_example(
    c(
      'use "cattaneo2.dta", clear',
      "gmm (eq1: bweight - {xb:ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1)}) (eq2: {xb:0.mbsmoke} + {xb:0bn.mbsmoke#c.mage}*mage + {xb:0bn.mbsmoke#1.prenatal1}*1.prenatal1 - {m0}) (eq3: {xb:1.mbsmoke} + {xb:1.mbsmoke#c.mage}*mage + {xb:1.mbsmoke#1.prenatal1}*1.prenatal1 - {m1}), instruments(eq1: ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1), noconstant) instruments(eq2 eq3:) winitial(identity) onestep"
    ),
    data = "cattaneo2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+8")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+8")
  expect_manual_output_match(res, "Initial weight matrix: Identity")
  expect_manual_row_approx(res, "^\\s*Nonsmoker\\s+", c(3073.201, 48.65751, 63.16, 0.000, 2977.834, 3168.568), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*Smoker\\s+", c(3217.973, 93.57647, 34.39, 0.000, 3034.566, 3401.379), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*/m0\\s+", c(3407.506, 9.340852, 364.80, 0.000, 3389.198, 3425.813), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*/m1\\s+", c(3138.23, 21.19093, 148.09, 0.000, 3096.696, 3179.763), tol = 1e-3)
  expect_manual_output_match(res, "Instruments for equation eq2: _cons")
  expect_manual_output_match(res, "Instruments for equation eq3: _cons")
})

test_that("gmm: manual example 5 margins after gmm with unconditional VCE", {
  res <- run_manual_example(
    c(
      'use "cattaneo2.dta", clear',
      "gmm (eq1: bweight - {xb:ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1)}), instruments(eq1: ibn.mbsmoke ibn.mbsmoke#(c.mage i.prenatal1), noconstant) onestep",
      "margins i.mbsmoke, vce(unconditional)",
      "margins r.mbsmoke, vce(unconditional) contrast(nowald)"
    ),
    data = "cattaneo2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive margins")
  expect_manual_row_approx(res, "^\\s*Nonsmoker\\s+", c(3407.506, 9.341858, 364.76, 0.000, 3389.196, 3425.815), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*Smoker\\s+", c(3138.23, 21.19321, 148.08, 0.000, 3096.692, 3179.768), tol = 1e-3)
  expect_manual_output_match(res, "Contrasts of predictive margins")
  expect_manual_row_approx(res, "\\(Smoker vs Nonsmoker\\)\\s+", c(-269.2759, 23.16069, -314.67, -223.8818), tol = 1e-3)
})

test_that("gmm: manual example 6 exponential (Poisson) regression", {
  res <- run_manual_example(
    c(
      'use "docvisits.dta", clear',
      "gmm (docvis - exp({xb:private chronic female income _cons})), instruments(private chronic female income) onestep"
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: model is exactly identified\\.")
  expect_manual_output_match(res, "Number of parameters =\\s+5")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+5")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+4,412")
  expect_manual_row_approx(res, "^\\s*private\\s+", c(0.7986654, 0.1089891, 7.33, 0.000, 0.5850507, 1.01228), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*chronic\\s+", c(1.091865, 0.0559888, 19.50, 0.000, 0.9821291, 1.201601), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*female\\s+", c(0.4925481, 0.0585298, 8.42, 0.000, 0.3778317, 0.6072644), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.003557, 0.0010824, 3.29, 0.001, 0.0014356, 0.0056784), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.2297263, 0.1108607, -2.07, 0.038, -0.4470093, -0.0124434), tol = 1e-5)
  expect_manual_output_match(res, "Instruments for equation 1: private chronic female income _cons")
})

test_that("gmm: manual example 7 comparison of GMM and maximum likelihood probit", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (foreign*normalden({xb:gear_ratio length headroom _cons})/ normal({xb:}) - (1-foreign)*normalden({xb:})/(1-normal({xb:}))), instruments(gear_ratio length headroom) onestep",
      "estimates store ml",
      "gmm (foreign - normal({xb:gear_ratio length headroom _cons})), instruments(gear_ratio length headroom) onestep",
      "estimates store gmm",
      "estimates table ml gmm, b se"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variable\\s+ml\\s+gmm")
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(2.9586277, 2.8489213), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-0.02148933, -0.02056033), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*headroom\\s+", c(0.01136927, 0.02240761), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-6.0222289, -5.8595615), tol = 1e-4)
  expect_manual_output_match(res, "Legend: b/se")
})

test_that("gmm: manual example 7 GMM probit moment equation", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (foreign - normal({xb:gear_ratio length headroom _cons})), instruments(gear_ratio length headroom) onestep"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+4")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+4")
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(2.8489213, 0.63570247), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-0.02056033, 0.01396954), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*headroom\\s+", c(0.02240761, 0.2849891), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-5.8595615, 3.5188029), tol = 1e-4)
})

test_that("gmm: manual example 8 exponential regression with endogenous regressors", {
  res <- run_manual_example(
    c(
      'use "docvisits.dta", clear',
      "gmm (docvis - exp({xb:private chronic female income _cons})), instruments(private chronic female age black hispanic) twostep"
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+5")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+7")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+4,412")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")
  expect_manual_row_approx(res, "^\\s*private\\s+", c(0.535335, 0.1599039, 3.35, 0.001, 0.2219291, 0.8487409), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*chronic\\s+", c(1.090126, 0.0617659, 17.65, 0.000, 0.9690668, 1.211185), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*female\\s+", c(0.6636579, 0.0959884, 6.91, 0.000, 0.4755241, 0.8517918), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0142855, 0.0027162, 5.26, 0.000, 0.0089618, 0.0196092), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.5983477, 0.138433, -4.32, 0.000, -0.8696713, -0.327024), tol = 1e-5)
  expect_manual_output_match(res, "Instruments for equation 1: private chronic female age black hispanic _cons")
})

test_that("gmm: manual example 9 analytic derivatives for single-equation model", {
  res <- run_manual_example(
    c(
      'use "docvisits.dta", clear',
      "gmm (docvis - exp({b0} + {b1}*income)), instruments(income) deriv(/b0 = -1*exp({b0} + {b1}*income)) deriv(/b1 = -1*income*exp({b0}+{b1}*income)) onestep"
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+2")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+2")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+4,412")
  expect_manual_row_approx(res, "^\\s*/b0\\s+", c(1.204888, 0.0462355, 26.06, 0.000, 1.114268, 1.295507), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*/b1\\s+", c(0.0046702, 0.0009715, 4.81, 0.000, 0.0027662, 0.0065743), tol = 1e-5)
  expect_manual_output_match(res, "Instruments for equation 1: income _cons")
})

test_that("gmm: manual example 9 exponential scalar parameters without analytic deriv()", {
  res <- run_manual_example(
    c(
      'use "docvisits.dta", clear',
      "gmm (docvis - exp({b0} + {b1}*income)), instruments(income) onestep"
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+2")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+2")
  expect_manual_row_approx(res, "^\\s*/b0\\s+", c(1.204888, 0.0462355, 26.06, 0.000, 1.114268, 1.295507), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*/b1\\s+", c(0.0046702, 0.0009715, 4.81, 0.000, 0.0027662, 0.0065743), tol = 1e-5)
})

test_that("gmm: manual example 10 analytic derivatives with linear combination", {
  res <- run_manual_example(
    c(
      'use "docvisits.dta", clear',
      "gmm (docvis - exp({xb:private chronic female income _cons})), instruments(private chronic female age black hispanic) derivative(/xb = -1*exp({xb:}))"
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+5")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+7")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+4,412")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")
  expect_manual_row_approx(res, "^\\s*private\\s+", c(0.535335, 0.159904, 3.35, 0.001, 0.221929, 0.848741), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*chronic\\s+", c(1.090126, 0.0617659, 17.65, 0.000, 0.9690668, 1.211185), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*female\\s+", c(0.6636579, 0.0959885, 6.91, 0.000, 0.475524, 0.8517918), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0142855, 0.0027162, 5.26, 0.000, 0.0089618, 0.0196092), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.5983477, 0.138433, -4.32, 0.000, -0.8696714, -0.327024), tol = 1e-5)
})

test_that("gmm: manual example 11 panel Poisson with strictly exogenous regressors", {
  res <- run_manual_example(
    c(
      "program define gmm_poi",
      "    version 19",
      "    syntax varlist if, at(name)",
      "    quietly {",
      "        tempvar mu mubar ybar",
      "        generate double `mu' = exp(x1*`at'[1,1] + x2*`at'[1,2] + x3*`at'[1,3]) `if'",
      "        egen double `mubar' = mean(`mu') `if', by(id)",
      "        egen double `ybar' = mean(y) `if', by(id)",
      "        replace `varlist' = y - `mu'*`ybar'/`mubar' `if'",
      "    }",
      "end",
      'use "poisson1.dta", clear',
      "gmm gmm_poi, nequations(1) parameters(b1 b2 b3) instruments(x1 x2 x3, noconstant) vce(cluster id) onestep"
    ),
    data = "poisson1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+3")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+3")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+409")
  expect_manual_output_match(res, "45 clusters in id")
  expect_manual_row_approx(res, "^\\s*/b1\\s+", c(1.94866, 0.1000265, 19.48, 0.000, 1.752612, 2.144709), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b2\\s+", c(-2.966119, 0.0923592, -32.12, 0.000, -3.14714, -2.785099), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b3\\s+", c(1.008634, 0.1156561, 8.72, 0.000, 0.781952, 1.235315), tol = 1e-4)
  expect_manual_output_match(res, "Instruments for equation 1: x1 x2 x3")
})

test_that("gmm: manual example 12 panel Poisson using matrix score and subset refit", {
  res <- run_manual_example(
    c(
      "program define gmm_poieq",
      "    version 19",
      "    syntax varlist if, at(name)",
      "    quietly {",
      "        tempvar mu mubar ybar",
      "        matrix score double `mu' = `at' `if', eq(#1)",
      "        replace `mu' = exp(`mu')",
      "        egen double `mubar' = mean(`mu') `if', by(id)",
      "        egen double `ybar' = mean(y) `if', by(id)",
      "        replace `varlist' = y - `mu'*`ybar'/`mubar' `if'",
      "    }",
      "end",
      'use "poisson1.dta", clear',
      "gmm gmm_poieq, nequations(1) parameters({y:x1 x2 x3}) instruments(x1 x2 x3, noconstant) vce(cluster id) onestep",
      "gmm gmm_poieq, nequations(1) parameters(y:x1 y:x3) instruments(x1 x3, noconstant) vce(cluster id) onestep"
    ),
    data = "poisson1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+409")
  expect_manual_output_match(res, "45 clusters in id")
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(1.94866, 0.1000265, 19.48, 0.000, 1.752612, 2.144709), tol = 1e-4, label = "full_x1")
  expect_manual_row_approx(res, "^\\s*x2\\s+", c(-2.966119, 0.0923592, -32.12, 0.000, -3.14714, -2.785099), tol = 1e-4, label = "full_x2")
  expect_manual_row_approx(res, "^\\s*x3\\s+", c(1.008634, 0.1156561, 8.72, 0.000, 0.781952, 1.235315), tol = 1e-4, label = "full_x3")
  # Subset refit y:x1 y:x3 (R oracle analytic Jacobian + cluster sandwich)
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(1.916336, 0.1810034), tol = 1e-4, label = "sub_x1")
  expect_manual_row_approx(res, "^\\s*x3\\s+", c(1.081414, 0.2278901), tol = 1e-4, label = "sub_x3")
})

test_that("gmm: manual example 13 panel Poisson with predetermined regressors", {
  res <- run_manual_example(
    c(
      "program define gmm_poipre",
      "    version 19",
      "    syntax varlist if, at(name) mylhs(varlist)",
      "    quietly {",
      "        tempvar mu",
      "        matrix score double `mu' = `at' `if', eq(#1)",
      "        replace `mu' = exp(`mu')",
      "        replace `varlist' = L.`mylhs' - L.`mu'*`mylhs'/`mu' `if'",
      "    }",
      "end",
      'use "poisson1.dta", clear',
      "gmm gmm_poipre, mylhs(y) nequations(1) vce(cluster id) onestep parameters({y:x1 x2 x3}) instruments(L.(x1 x2 x3), noconstant)"
    ),
    data = "poisson1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+364")
  expect_manual_output_match(res, "45 clusters in id")
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(2.088246, 0.2513626, 8.31, 0.000, 1.595584, 2.580907), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*x2\\s+", c(-2.905504, 0.2133908, -13.62, 0.000, -3.323742, -2.487266), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*x3\\s+", c(1.121081, 0.201654, 5.56, 0.000, 0.7258459, 1.516315), tol = 1e-4)
  expect_manual_output_match(res, "Instruments for equation 1: L\\.x1 L\\.x2 L\\.x3")
})

test_that("gmm: manual example 14 panel Poisson with endogenous regressors", {
  res <- run_manual_example(
    c(
      "program define gmm_poiend",
      "    version 19",
      "    syntax varlist if, at(name)",
      "    quietly {",
      "        tempvar mu",
      "        matrix score double `mu' = `at' `if', eq(#1)",
      "        replace `mu' = exp(`mu')",
      "        local mylhs : coleq `at'",
      "        local mylhs : word 1 of `mylhs'",
      "        replace `varlist' = `mylhs'/`mu' - L.`mylhs'/L.`mu' `if'",
      "    }",
      "end",
      'use "poisson2.dta", clear',
      "gmm gmm_poiend, nequations(1) vce(cluster id) onestep parameters(y:x1 y:x2 y:x3) instruments(x1 x2 L2.x3, noconstant)"
    ),
    data = "poisson2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+3,766")
  expect_manual_output_match(res, "500 clusters in id")
  expect_manual_row_approx(res, "^\\s*x1\\s+", c(1.8141, 0.2688318, 6.75, 0.000, 1.2872, 2.341001), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*x2\\s+", c(-2.982671, 0.1086666, -27.45, 0.000, -3.195653, -2.769688), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*x3\\s+", c(4.126518, 6.369334, 0.65, 0.517, -8.357147, 16.61018), tol = 1e-3)
  expect_manual_output_match(res, "Instruments for equation 1: x1 x2 L2\\.x3")
})

test_that("gmm: manual example 15 Euler equation with time-series operators and HAC NW 4", {
  res <- run_manual_example(
    c(
      'use "cr.dta", clear',
      "generate cgrowth = c / L.c",
      "gmm (1 - {b=1}*(1+F.r)*(F.c/c)^(-1*{gamma=1})), inst(L.r L2.r cgrowth L.cgrowth) wmat(hac nw 4) twostep"
    ),
    data = "cr"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+2")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+5")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+239")
  expect_manual_output_match(res, "GMM weight matrix:\\s+HAC Bartlett 4")
  expect_manual_row_approx(res, "^\\s*/b\\s+", c(0.9204617, 0.0134646, 68.36, 0.000, 0.8940716, 0.9468518), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/gamma\\s+", c(-4.222361, 1.473895, -2.86, 0.004, -7.111143, -1.333579), tol = 1e-3)
  expect_manual_output_match(res, "HAC standard errors based on Bartlett kernel with 4 lags\\.")
  expect_manual_output_match(res, "Instruments for equation 1: L\\.r L2\\.r cgrowth L\\.cgrowth _cons")
})

test_that("gmm: manual example 16 3SLS two-equation system estimation", {
  res <- run_manual_example(
    c(
      'use "klein.dta", clear',
      "gmm (eq1: consump - {xb: wagepriv wagegovt _cons}) (eq2: wagepriv - {xc: consump govt capital1 _cons}), instruments(eq1: wagegovt govt capital1) instruments(eq2: wagegovt govt capital1) winitial(unadjusted, independent) wmatrix(unadjusted) twostep"
    ),
    data = "klein"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+7")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+8")
  expect_manual_output_match(res, "Initial weight matrix: Unadjusted\\s+Number of obs\\s+=\\s+22")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Unadjusted")
  expect_manual_row_approx(res, "^\\s*wagepriv\\s+", c(0.8012754, 0.1279329, 6.26, 0.000, 0.5505314, 1.052019), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*wagegovt\\s+", c(1.029531, 0.3048424, 3.38, 0.001, 0.432051, 1.627011), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(19.3559, 3.583772, 5.40, 0.000, 12.33184, 26.37996), tol = 1e-3, label = "xb_cons")
  expect_manual_row_approx(res, "^\\s*consump\\s+", c(0.4026076, 0.2567312, 1.57, 0.117, -0.1005764, 0.9057916), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*govt\\s+", c(1.177792, 0.5421253, 2.17, 0.030, 0.1152461, 2.240338), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*capital1\\s+", c(-0.0281145, 0.0572111, -0.49, 0.623, -0.1402462, 0.0840173), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(14.63026, 10.26693, 1.42, 0.154, -5.492552, 34.75306), tol = 1e-3, label = "xc_cons")
  expect_manual_output_match(res, "Instruments for equation eq1: wagegovt govt capital1 _cons")
  expect_manual_output_match(res, "Instruments for equation eq2: wagegovt govt capital1 _cons")
})

test_that("gmm: manual example 17 Arellano-Bond one-step estimator", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "gmm (D.n - {rho}*LD.n - {xb:D.w LD.w D.k LD.k}), xtinstruments(n, lags(2/.)) instruments(D.w LD.w D.k LD.k, noconstant) deriv(/rho = -1*LD.n) deriv(/xb = -1) winitial(xt D) onestep"
    ),
    data = "abdata"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+5")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+32")
  expect_manual_output_match(res, "Initial weight matrix: XT D\\s+Number of obs\\s+=\\s+751")
  expect_manual_output_match(res, "140 clusters in id")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.8041712, 0.1199819, 6.70, 0.000, 0.5690111, 1.039331), tol = 1e-4, label = "rho")
  expect_manual_row_approx(res, "^\\s*D1\\.\\s+", c(-0.5600476, 0.1619472, -3.46, 0.001, -0.8774583, -0.242637), tol = 1e-4, label = "D_w")
  expect_manual_row_approx(res, "^\\s*LD\\.\\s+", c(0.3946699, 0.1092229, 3.61, 0.000, 0.1805969, 0.6087429), tol = 1e-4, label = "LD_w")
  expect_manual_row_approx(res, "^\\s*D1\\.\\s+", c(0.3520286, 0.0536546, 6.56, 0.000, 0.2468676, 0.4571897), tol = 1e-4, label = "D_k")
  expect_manual_row_approx(res, "^\\s*LD\\.\\s+", c(-0.2160435, 0.0679689, -3.18, 0.001, -0.3492601, -0.0828269), tol = 1e-4, label = "LD_k")
  expect_manual_output_match(res, "XT-style: L\\(2/\\.\\)\\.n")
  expect_manual_output_match(res, "Standard: D\\.w LD\\.w D\\.k LD\\.k")
})

test_that("gmm: manual example 18 two-step Arellano-Bond estimator", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "gmm (D.n - {rho}*LD.n - {xb:D.w LD.w D.k LD.k}), xtinstruments(n, lags(2/.)) instruments(D.w LD.w D.k LD.k, noconstant) deriv(/rho = -1*LD.n) deriv(/xb = -1) winitial(xt D) wmatrix(robust) vce(unadjusted)"
    ),
    data = "abdata"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+5")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+32")
  expect_manual_output_match(res, "Initial weight matrix: XT D\\s+Number of obs\\s+=\\s+751")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.8044783, 0.0534763, 15.04, 0.000, 0.6996667, 0.90929), tol = 1e-4, label = "rho")
  expect_manual_row_approx(res, "^\\s*D1\\.\\s+", c(-0.5154978, 0.0335506, -15.36, 0.000, -0.5812557, -0.4497399), tol = 1e-4, label = "D_w")
  expect_manual_row_approx(res, "^\\s*LD\\.\\s+", c(0.4059309, 0.0637294, 6.37, 0.000, 0.2810235, 0.5308384), tol = 1e-4, label = "LD_w")
  expect_manual_row_approx(res, "^\\s*D1\\.\\s+", c(0.3556204, 0.0390892, 9.10, 0.000, 0.2790071, 0.4322337), tol = 1e-4, label = "D_k")
  expect_manual_row_approx(res, "^\\s*LD\\.\\s+", c(-0.2204521, 0.046439, -4.75, 0.000, -0.3114709, -0.1294332), tol = 1e-4, label = "LD_k")
})

test_that("gmm: manual example 19 Arellano-Bond estimator with constant term (with and without deriv)", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "gmm (D.n - {rho}*LD.n) (n - {alpha} - {rho}*L.n), xtinstruments(1: n, lags(2/.)) instruments(1:, noconstant) onestep winitial(xt DL) vce(unadj) nocommonesample",
      "gmm (D.n - {rho}*LD.n) (n - {alpha} - {rho}*L.n), xtinstruments(1: n, lags(2/.)) instruments(1:, noconstant) derivative(1/rho = -1*LD.n) derivative(2/alpha = -1) derivative(2/rho = -1*L.n) winitial(xt DL) vce(unadj) nocommonesample onestep"
    ),
    data = "abdata"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+2")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+29")
  expect_manual_output_match(res, "Initial weight matrix: XT DL")
  expect_manual_row_approx(res, "^\\s*/rho\\s+", c(1.023349, 0.0608293, 16.82, 0.000, 0.9041259, 1.142572), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/alpha\\s+", c(-0.0690864, 0.0660343, -1.05, 0.295, -0.1985112, 0.0603384), tol = 1e-4)
  expect_manual_output_match(res, "Number of observations for equation 1: 751")
  expect_manual_output_match(res, "Number of observations for equation 2: 891")
})

test_that("gmm: manual example 20 Arellano-Bover/Blundell-Bond estimator", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "gmm (n - {rho}*L.n - {w}*w - {lagw}*L.w - {c}) (D.n - {rho}*LD.n - {w}*D.w - {lagw}*LD.w), xtinst(1: D.n, lags(1/1)) xtinst(2: n, lags(2/.)) inst(2: D.w LD.w, noconstant) deriv(1/rho = -1*L.n) deriv(1/w = -1*w) deriv(1/lagw = -1*L.w) deriv(1/c = -1) deriv(2/rho = -1*LD.n) deriv(2/w = -1*D.w) deriv(2/lagw = -1*LD.w) winit(xt LD) wmatrix(robust) vce(unadjusted) nocommonesample"
    ),
    data = "abdata"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+4")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+39")
  expect_manual_output_match(res, "Initial weight matrix: XT LD")
  expect_manual_output_match(res, "GMM weight matrix:\\s+Robust")
  expect_manual_row_approx(res, "^\\s*/rho\\s+", c(1.122738, 0.0206512, 54.37, 0.000, 1.082263, 1.163214), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/w\\s+", c(-0.6719909, 0.0246148, -27.30, 0.000, -0.7202351, -0.6237468), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/lagw\\s+", c(0.571274, 0.0403243, 14.17, 0.000, 0.4922398, 0.6503083), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/c\\s+", c(0.154309, 0.17241, 0.90, 0.371, -0.1836084, 0.4922263), tol = 1e-4)
  expect_manual_output_match(res, "Number of observations for equation 1: 891")
  expect_manual_output_match(res, "Number of observations for equation 2: 751")
})

test_that("gmm: manual example 21 moment-evaluator hasderivatives and numeric comparison", {
  res <- run_manual_example(
    c(
      "program define gmm_poideriv",
      "    version 19",
      "    syntax varlist if, at(name) [derivatives(varlist)]",
      "    quietly {",
      "        tempvar mu mubar ybar",
      "        generate double `mu' = exp(x1*`at'[1,1] + x2*`at'[1,2] + x3*`at'[1,3]) `if'",
      "        egen double `mubar' = mean(`mu') `if', by(id)",
      "        egen double `ybar' = mean(y) `if', by(id)",
      "        replace `varlist' = y - `mu'*`ybar'/`mubar' `if'",
      '        if "`derivatives\'" == "" {',
      "            exit",
      "        }",
      "        tempvar work x1mubar x2mubar x3mubar",
      "        generate double `work' = x1*`mu' `if'",
      "        egen double `x1mubar' = mean(`work') `if', by(id)",
      "        replace `work' = x2*`mu' `if'",
      "        egen double `x2mubar' = mean(`work') `if', by(id)",
      "        replace `work' = x3*`mu' `if'",
      "        egen double `x3mubar' = mean(`work') `if', by(id)",
      "        local d1: word 1 of `derivatives'",
      "        local d2: word 2 of `derivatives'",
      "        local d3: word 3 of `derivatives'",
      "        replace `d1' = -1*`mu'*`ybar'/`mubar'^2*(x1*`mubar' - `x1mubar')",
      "        replace `d2' = -1*`mu'*`ybar'/`mubar'^2*(x2*`mubar' - `x2mubar')",
      "        replace `d3' = -1*`mu'*`ybar'/`mubar'^2*(x3*`mubar' - `x3mubar')",
      "    }",
      "end",
      'use "poisson1.dta", clear',
      "gmm gmm_poideriv, nequations(1) parameters(b1 b2 b3) instruments(x1 x2 x3, noconstant) vce(cluster id) onestep hasderivatives",
      "gmm gmm_poideriv, nequations(1) parameters(b1 b2 b3) instruments(x1 x2 x3, noconstant) vce(cluster id) onestep"
    ),
    data = "poisson1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+409")
  expect_manual_output_match(res, "45 clusters in id")
  expect_manual_row_approx(res, "^\\s*/b1\\s+", c(1.94866, 0.1000265, 19.48, 0.000, 1.752612, 2.144709), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b2\\s+", c(-2.966119, 0.0923592, -32.12, 0.000, -3.14714, -2.785099), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b3\\s+", c(1.008634, 0.1156561, 8.72, 0.000, 0.781952, 1.235315), tol = 1e-4)
})

test_that("gmm: manual example 22 moment-evaluator haslfderivatives", {
  res <- run_manual_example(
    c(
      "program define gmm_poideriv2",
      "    version 19",
      "    syntax varlist if, at(name) [derivatives(varlist)]",
      "    quietly {",
      "        tempvar mu",
      "        matrix score double `mu' = `at' `if', eq(#1)",
      "        replace `mu' = exp(`mu')",
      "        local depvar : coleq `at'",
      "        local depvar : word 1 of `depvar'",
      "        replace `varlist' = `depvar' - `mu' `if'",
      '        if "`derivatives\'" == "" {',
      "            exit",
      "        }",
      "        replace `derivatives' = -1*`mu' `if'",
      "    }",
      "end",
      'use "docvisits.dta", clear',
      "gmm gmm_poideriv2, nequations(1) instruments(private chronic female age black hispanic) parameters({docvis:private chronic female income _cons}) haslfderivatives"
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of parameters =\\s+5")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+7")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+4,412")
  expect_manual_row_approx(res, "^\\s*private\\s+", c(0.535335, 0.159904, 3.35, 0.001, 0.221929, 0.848741), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*chronic\\s+", c(1.090126, 0.0617659, 17.65, 0.000, 0.9690668, 1.211185), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*female\\s+", c(0.6636579, 0.0959885, 6.91, 0.000, 0.475524, 0.8517918), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*income\\s+", c(0.0142855, 0.0027162, 5.26, 0.000, 0.0089618, 0.0196092), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.5983477, 0.138433, -4.32, 0.000, -0.8696714, -0.327024), tol = 1e-5)
})

test_that("gmm: manual example 23 panel Poisson with derivatives and frequency weights", {
  res <- run_manual_example(
    c(
      "program define gmm_poiderivfw",
      "    version 19",
      "    syntax varlist if [fweight/], at(name) [derivatives(varlist)]",
      "    quietly {",
      '        if "`exp\'" == "" {',
      "            local exp 1",
      "        }",
      "        tempvar mu mubar ybar sumwt",
      "        generate double `mu' = exp(x1*`at'[1,1] + x2*`at'[1,2] + x3*`at'[1,3]) `if'",
      "        bysort id: generate double `sumwt' = sum(`exp')",
      "        by id: generate double `mubar' = sum(`mu'*`exp')",
      "        by id: generate double `ybar' = sum(y*`exp')",
      "        by id: replace `mubar' = `mubar'[_N] / `sumwt'[_N]",
      "        by id: replace `ybar' = `ybar'[_N] / `sumwt'[_N]",
      "        replace `varlist' = y - `mu'*`ybar'/`mubar' `if'",
      '        if "`derivatives\'" == "" {',
      "            exit",
      "        }",
      "        tempvar work x1mubar x2mubar x3mubar",
      "        generate double `work' = x1*`mu' `if'",
      "        by id: generate double `x1mubar' = sum(`work'*`exp')",
      "        by id: replace `x1mubar' = `x1mubar'[_N] / `sumwt'[_N]",
      "        replace `work' = x2*`mu' `if'",
      "        by id: generate double `x2mubar' = sum(`work'*`exp')",
      "        by id: replace `x2mubar' = `x2mubar'[_N] / `sumwt'[_N]",
      "        replace `work' = x3*`mu' `if'",
      "        by id: generate double `x3mubar' = sum(`work'*`exp')",
      "        by id: replace `x3mubar' = `x3mubar'[_N] / `sumwt'[_N]",
      "        local d1: word 1 of `derivatives'",
      "        local d2: word 2 of `derivatives'",
      "        local d3: word 3 of `derivatives'",
      "        replace `d1' = -1*`mu'*`ybar'/`mubar'^2*(x1*`mubar' - `x1mubar')",
      "        replace `d2' = -1*`mu'*`ybar'/`mubar'^2*(x2*`mubar' - `x2mubar')",
      "        replace `d3' = -1*`mu'*`ybar'/`mubar'^2*(x3*`mubar' - `x3mubar')",
      "    }",
      "end",
      'use "poissonwts.dta", clear',
      "gmm gmm_poiderivfw [fw=fwt], nequations(1) parameters(b1 b2 b3) instruments(x1 x2 x3, noconstant) vce(cluster id) onestep hasderivatives",
      "expand fw",
      "gmm gmm_poiderivfw, nequations(1) parameters(b1 b2 b3) instruments(x1 x2 x3, noconstant) vce(cluster id) onestep"
    ),
    data = "poissonwts"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+819")
  expect_manual_output_match(res, "45 clusters in id")
  expect_manual_row_approx(res, "^\\s*/b1\\s+", c(1.967766, 0.111795, 17.60, 0.000, 1.748652, 2.186881), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b2\\s+", c(-3.060838, 0.0935561, -32.72, 0.000, -3.244205, -2.877472), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/b3\\s+", c(1.037594, 0.1184227, 8.76, 0.000, 0.80549, 1.269698), tol = 1e-4)
})
