# Stata 19 Base Reference Manual — gmm
# https://www.stata.com/manuals/rgmm.pdf
#
# Example 1 fits OLS via the just-identified GMM moment condition:
#   gmm (mpg - {b1}*weight - {b2}*length - {b0}), instruments(weight length)
#
# Example 2 fits instrumental-variables regression with 2SLS moment conditions:
#   gmm (rent - {xb:hsngval pcturban _cons}),
#       instruments(pcturban faminc reg2-reg4) vce(unadjusted) onestep

test_that("gmm: manual example 1 OLS regression moment conditions", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "gmm (mpg - {b1}*weight - {b2}*length - {b0}), instruments(weight length)"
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
