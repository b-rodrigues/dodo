# Stata 19 Base Reference Manual — ivregress
# https://www.stata.com/manuals/rivregress.pdf
#
# Example 1 fits 2SLS for state rental rates with hsngval instrumented by
# faminc and region indicators:
#   ivregress 2sls rent pcturban (hsngval = faminc i.region)
# Example 2 refits the same model by LIML.
# Example 3 fits heteroskedastic GMM with wmatrix(robust).

test_that("ivregress: manual example 1 2SLS estimator", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Instrumental-variables 2SLS regression\\s+Number of obs\\s+=\\s+50")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+90\\.76")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.5989")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+22\\.166")
  expect_manual_output_match(res, "hsngval\\s+\\.0022398\\s+\\.0003284\\s+6\\.82\\s+0\\.000\\s+\\.0015961\\s+\\.0028836")
  expect_manual_output_match(res, "pcturban\\s+\\.081516\\s+\\.2987652\\s+0\\.27\\s+0\\.785\\s+-\\s*\\.504053\\s+\\.667085")
  expect_manual_output_match(res, "_cons\\s+120\\.7065\\s+15\\.22839\\s+7\\.93\\s+0\\.000\\s+90\\.85942\\s+150\\.5536")
  expect_manual_output_match(res, "Endogenous: hsngval")
  expect_manual_output_match(res, "Exogenous: pcturban faminc 2\\.region 3\\.region 4\\.region")
})

test_that("ivregress: manual example 2 LIML estimator", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress liml rent pcturban (hsngval = faminc i.region)"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Instrumental-variables LIML regression\\s+Number of obs\\s+=\\s+50")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+75\\.71")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.4901")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+24\\.992")
  expect_manual_output_match(res, "hsngval\\s+\\.0026686\\s+\\.0004173\\s+6\\.39\\s+0\\.000\\s+\\.0018507\\s+\\.0034865")
  expect_manual_output_match(res, "pcturban\\s+-\\s*\\.1827391\\s+\\.3571132\\s+-0\\.51\\s+0\\.609\\s+-\\s*\\.8826681\\s+\\.5171899")
  expect_manual_output_match(res, "_cons\\s+117\\.6087\\s+17\\.22625\\s+6\\.83\\s+0\\.000\\s+83\\.84587\\s+151\\.3715")
})

test_that("ivregress: manual example 3 GMM estimator with robust weight matrix", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress gmm rent pcturban (hsngval = faminc i.region), wmatrix(robust)"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Instrumental-variables GMM regression\\s+Number of obs\\s+=\\s+50")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+112\\.09")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6616")
  expect_manual_output_match(res, "GMM weight matrix: Robust\\s+Root MSE\\s+=\\s+20\\.358")
  expect_manual_output_match(res, "hsngval\\s+\\.0014643\\s+\\.0004473\\s+3\\.27\\s+0\\.001\\s+\\.0005877\\s+\\.002341")
  expect_manual_output_match(res, "pcturban\\s+\\.7615482\\s+\\.2895105\\s+2\\.63\\s+0\\.009\\s+\\.1941181\\s+1\\.328978")
  expect_manual_output_match(res, "_cons\\s+112\\.1227\\s+10\\.80234\\s+10\\.38\\s+0\\.000\\s+90\\.95052\\s+133\\.2949")
})

test_that("ivregress: R oracle reproduces manual 2SLS fit and sample", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hsng")))
  expect_equal(dim(d), c(50L, 12L))
  expect_equal(as.integer(table(d$region)), c(9L, 12L, 16L, 13L))

  first_stage <- lm(hsngval ~ pcturban + faminc + factor(region), data = d)
  d$hsngval_hat <- fitted(first_stage)
  second_stage <- lm(rent ~ hsngval_hat + pcturban, data = d)
  b <- unname(coef(second_stage)[c("(Intercept)", "hsngval_hat", "pcturban")])

  expect_equal(round(b[2], 7), 0.0022398)
  expect_equal(round(b[3], 6), 0.081516)
  expect_equal(round(b[1], 4), 120.7065)

  u <- d$rent - (b[1] + b[2] * d$hsngval + b[3] * d$pcturban)
  expect_equal(round(1 - sum(u^2) / sum((d$rent - mean(d$rent))^2), 4), 0.5989)
  expect_equal(round(sqrt(sum(u^2) / nrow(d)), 3), 22.166)
})
