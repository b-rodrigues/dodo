# Stata 19 Meta-Analysis Reference Manual — meta mvregress
# https://www.stata.com/manuals/metametamvregress.pdf
#
# Examples 1-11: bivariate constant-only REML, univariate vs bivariate
# meta-regression, independence equivalence, estat heterogeneity (Cochran/JWR/White),
# Jackson-White-Riley method, Jackson-Riley SE adjustment, wsevariables + wcorr(0),
# missing outcomes (smokecess), independent/identity/exchangeable covariance +
# estat recovariance, fixed(Sigma) sensitivity, and fixed-effects (systolicbp).

test_that("meta mvregress examples 1-6: periodontal bivariate analyses", {
  res <- run_manual_example(
    c(
      'use "periodontal.dta", clear',
      'display "EX1"',
      "meta mvregress y1 y2, wcovvariables(v11 v12 v22)",
      'display "EX2A"',
      "meta mvregress y1 = pubyear, wsevariables(s1)",
      'display "EX2B"',
      "meta mvregress y2 = pubyear, wsevariables(s2)",
      'display "EX2C"',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*)",
      'display "EX3"',
      "meta mvregress y1 y2 = pubyear, wsevariables(s1 s2) wcorrelations(0) random(reml, covariance(independent))",
      'display "EX4"',
      "quietly meta mvregress y1 y2 = pubyear, wcovvariables(v*)",
      "estat heterogeneity",
      'display "EX4W"',
      "estat heterogeneity, white",
      'display "EX5"',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(jwriley)",
      'display "EX6"',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v*) random(reml, se(jriley))",
      'display "EX6_HET"',
      "estat heterogeneity",
      'display "EX6_PRED"',
      "predict double fit*, fitted",
      "predict double xb*, xb",
      "list fit1 fit2 xb1 xb2 in 1/2"
    ),
    data = "periodontal"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2A")
  expect_manual_output_match(e1, "Log restricted-likelihood\\s+=\\s+2\\.0823")
  expect_manual_output_match(e1, "Q_M = chi2\\(8\\) =\\s+128\\.23")
  expect_manual_row_approx(e1, "sd\\(y1\\)", c(0.1083191), tol = 1e-3)
  expect_manual_row_approx(e1, "sd\\(y2\\)", c(0.1806968), tol = 1e-3)
  expect_manual_row_approx(e1, "corr\\(y1,y2\\)", c(0.6087987), tol = 5e-3)

  e2c <- manual_section(res, "EX2C", "EX3")
  expect_manual_output_match(e2c, "Log restricted-likelihood\\s+=\\s+-3\\.5399")
  expect_manual_output_match(e2c, "Wald chi2\\(2\\)\\s+=\\s+0\\.40")
  expect_manual_output_match(e2c, "Q_M = chi2\\(6\\) =\\s+125\\.76")
  expect_manual_row_approx(e2c, "sd\\(y1\\)", c(0.1429917), tol = 1e-3)
  expect_manual_row_approx(e2c, "sd\\(y2\\)", c(0.2021314), tol = 1e-3)
  expect_manual_row_approx(e2c, "corr\\(y1,y2\\)", c(0.561385), tol = 5e-3)

  e3 <- manual_section(res, "EX3", "EX4")
  expect_manual_output_match(e3, "Log restricted-likelihood\\s+=\\s+-3\\.9644")
  expect_manual_output_match(e3, "Q_M = chi2\\(6\\) =\\s+120\\.10")

  e4 <- manual_section(res, "EX4", "EX4W")
  expect_manual_output_match(e4, "I2 \\(%\\)\\s*=\\s*95\\.23")
  expect_manual_output_match(e4, "H2\\s*=\\s*20\\.96")
  expect_manual_output_match(e4, "I2 \\(%\\)\\s*=\\s*85\\.26")
  expect_manual_output_match(e4, "I2 \\(%\\)\\s*=\\s*95\\.85")
  expect_manual_output_match(e4, "I2 \\(%\\)\\s*=\\s*91\\.57")

  e4w <- manual_section(res, "EX4W", "EX5")
  expect_manual_output_match(e4w, "I2 \\(%\\)\\s*=\\s*77\\.26")
  expect_manual_output_match(e4w, "I2 \\(%\\)\\s*=\\s*94\\.32")

  e5 <- manual_section(res, "EX5", "EX6")
  expect_manual_output_match(e5, "Method:\\s+Jackson-White-Riley")
  expect_manual_output_match(e5, "Wald chi2\\(2\\)\\s+=\\s+0\\.30")
  expect_manual_row_approx(e5, "sd\\(y1\\)", c(0.1547229), tol = 2e-3)
  expect_manual_row_approx(e5, "sd\\(y2\\)", c(0.2947281), tol = 2e-3)
  expect_manual_row_approx(e5, "corr\\(y1,y2\\)", c(0.6518347), tol = 5e-3)

  e6 <- manual_section(res, "EX6", "EX6_HET")
  expect_manual_output_match(e6, "F\\(2,\\s*6\\.00\\)\\s*=\\s*0\\.20")
  expect_manual_output_match(e6, "Prob > F\\s*=\\s*0\\.8249")
  # Verify every coefficient row has valid finite t-based CIs (ci_lb < b < ci_ub)
  coef_rows <- grep("^\\s*(pubyear|_cons)\\s+\\|", e6$lines, value = TRUE)
  expect_length(coef_rows, 4L)
  t6 <- qt(0.975, df = 6)
  for (ln in coef_rows) {
    vals <- as.numeric(regmatches(ln, gregexpr("-?(?:\\d+\\.\\d+|\\.\\d+)(?:[eE][+-]?\\d+)?", ln))[[1]])
    expect_length(vals, 6L)
    expect_true(all(is.finite(vals)), info = ln)
    expect_true(vals[5] < vals[1] && vals[1] < vals[6], info = ln)
    expect_equal(vals[1] - t6 * vals[2], vals[5], tolerance = 1e-3, info = ln)
    expect_equal(vals[1] + t6 * vals[2], vals[6], tolerance = 1e-3, info = ln)
  }

  # estat heterogeneity after se(jriley) must match unscaled JWR from EX4
  e6h <- manual_section(res, "EX6_HET", "EX6_PRED")
  expect_manual_output_match(e6h, "I2 \\(%\\)\\s*=\\s*95\\.23")
  expect_manual_output_match(e6h, "I2 \\(%\\)\\s*=\\s*85\\.26")
  expect_manual_output_match(e6h, "I2 \\(%\\)\\s*=\\s*95\\.85")
  expect_manual_output_match(e6h, "I2 \\(%\\)\\s*=\\s*91\\.57")

  # Multi-equation stub* expansion for fitted and xb
  e6p <- manual_section(res, "EX6_PRED")
  expect_manual_output_match(e6p, "fit1\\s+fit2\\s+xb1\\s+xb2")
  p_rows <- grep("^\\s*[12]\\.\\s+", e6p$lines, value = TRUE)
  expect_length(p_rows, 2L)
})

test_that("meta mvregress examples 7-11: telomerase, smokecess missing data, systolicbp fixed", {
  res <- run_manual_example(
    c(
      'use "telomerase.dta", clear',
      'display "EX7"',
      "meta mvregress y*, wsevariables(s*) wcorrelation(0) variance",
      'display "EX7_SD"',
      "estat sd",
      'use "smokecess.dta", clear',
      'display "EX8"',
      "meta mvregress y*, wcovvariables(v*) random(mle, covariance(independent)) cformat(%9.3f)",
      'display "EX9_ID"',
      "meta mvregress y*, wcovvariables(v*) random(mle, covariance(identity)) cformat(%9.3f)",
      'display "EX9_EX"',
      "meta mvregress y*, wcovvariables(v*) random(mle, covariance(exchangeable)) cformat(%9.3f)",
      'display "EX9_RC"',
      "estat recovariance",
      'display "EX10"',
      "matrix Sigma1 = (1,0,0\\0,1,0\\0,0,1)",
      "matrix Sigma2 = (1,0.4,0\\0.4,1,0\\0,0,1)",
      "matrix Sigma3 = (1,0.8,0\\0.8,1,0\\0,0,1)",
      "meta mvregress y*, wcovvariables(v*) random(mle, covariance(fixed(Sigma1)))",
      "estimates store corr0",
      "quietly meta mvregress y*, wcovvariables(v*) random(mle, covariance(fixed(Sigma2)))",
      "estimates store corr4",
      "quietly meta mvregress y*, wcovvariables(v*) random(mle, covariance(fixed(Sigma3)))",
      "estimates store corr8",
      "estimates table corr0 corr4 corr8, keep(yb:_cons yc:_cons yd:_cons) b(%8.3f) se(%8.3f)",
      'use "systolicbp.dta", clear',
      'display "EX11_ERR"',
      "capture noisily meta mvregress y*, wcovvariables(v*)",
      'display "EX11_RC=" _rc',
      'display "EX11_FIX"',
      "meta mvregress y*, wcovvariables(v*) fixed"
    ),
    data = c("telomerase", "smokecess", "systolicbp")
  )

  expect_identical(res$status, 0L, info = res$output)

  e7 <- manual_section(res, "EX7", "EX7_SD")
  expect_manual_output_match(e7, "Log restricted-likelihood\\s+=\\s+-24\\.4159")
  expect_manual_output_match(e7, "Q_M = chi2\\(18\\) =\\s+90\\.87")
  expect_manual_row_approx(e7, "var\\(y1\\)", c(0.2022309), tol = 5e-3)
  expect_manual_row_approx(e7, "var\\(y2\\)", c(2.583339), tol = 2e-2)
  expect_manual_row_approx(e7, "cov\\(y1,y2\\)", c(-0.7227936), tol = 2e-2)

  e7sd <- manual_section(res, "EX7_SD", "EX8")
  expect_manual_row_approx(e7sd, "sd\\(y1\\)", c(0.4497009), tol = 5e-3)
  expect_manual_row_approx(e7sd, "sd\\(y2\\)", c(1.607277), tol = 1e-2)

  e8 <- manual_section(res, "EX8", "EX9_ID")
  expect_manual_output_match(e8, "Number of obs\\s+=\\s+31")
  expect_manual_output_match(e8, "Number of studies\\s+=\\s+24")
  expect_manual_output_match(e8, "Log likelihood\\s+=\\s+-52\\.1068|-52\\.1067")
  expect_manual_output_match(e8, "Q_M = chi2\\(28\\) =\\s+204\\.22")
  expect_manual_row_approx(e8, "sd\\(yc\\)", c(0.694), tol = 1e-2)

  e9id <- manual_section(res, "EX9_ID", "EX9_EX")
  expect_manual_output_match(e9id, "Log likelihood\\s+=\\s+-54\\.5019|-54\\.5018")
  expect_manual_row_approx(e9id, "sd\\(yb yc yd\\)", c(0.580), tol = 5e-3)

  e9ex <- manual_section(res, "EX9_EX", "EX9_RC")
  expect_manual_output_match(e9ex, "Log likelihood\\s+=\\s+-53\\.3563")
  expect_manual_row_approx(e9ex, "sd\\(yb yc yd\\)", c(0.672), tol = 5e-3)
  expect_manual_row_approx(e9ex, "corr\\(yb yc yd\\)", c(0.817), tol = 1e-2)

  e9rc <- manual_section(res, "EX9_RC", "EX10")
  expect_manual_row_approx(e9rc, "^\\s*yb\\s+", c(0.451656), tol = 5e-3)
  expect_manual_row_approx(e9rc, "^\\s*yc\\s+", c(0.3690338, 0.451656), tol = 5e-3)

  e10 <- manual_section(res, "EX10", "EX11_ERR")
  expect_manual_output_match(e10, "0\\.429")
  expect_manual_output_match(e10, "0\\.472")
  expect_manual_output_match(e10, "0\\.566")

  expect_manual_num_approx(res, "EX11_RC", 459, tol = 1e-12)

  e11f <- manual_section(res, "EX11_FIX")
  expect_manual_output_match(e11f, "Number of obs\\s+=\\s+15")
  expect_manual_output_match(e11f, "Number of studies\\s+=\\s+6")
  expect_manual_output_match(e11f, "Q_M = chi2\\(10\\) =\\s+10\\.10")
  expect_manual_output_match(e11f, "\\.7560005|0\\.7560")
  expect_manual_output_match(e11f, "1\\.398708|1\\.3987")
  expect_manual_output_match(e11f, "1\\.745014|1\\.7450")
  expect_manual_output_match(e11f, "2\\.146055|2\\.1461")
  expect_manual_output_match(e11f, "2\\.141486|2\\.1415")
})
