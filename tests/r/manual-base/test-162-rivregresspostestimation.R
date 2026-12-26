# Stata 19 Base Reference Manual — ivregress postestimation
# https://www.stata.com/manuals/rivregresspostestimation.pdf
#
# Example 1 tests endogeneity of hsngval after 2SLS:
#   ivregress 2sls rent pcturban (hsngval = faminc i.region)
#   estat endogenous
# Example 2 repeats the test with vce(robust).
# Example 3 reports first-stage instrument diagnostics:
#   estat firststage
# Example 5 reports overidentification tests:
#   estat overid
#   ivregress 2sls ..., vce(robust); estat overid

test_that("ivregress postestimation: manual examples 1-2 tests of endogeneity", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)",
      "estat endogenous",
      "ivregress 2sls rent pcturban (hsngval = faminc i.region), vce(robust)",
      "estat endogenous"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Tests of endogeneity")
  expect_manual_output_match(res, "H0: Variables are exogenous")
  expect_manual_output_match(res, "Durbin \\(score\\) chi2\\(1\\)\\s+=\\s+12\\.8473\\s+\\(p = 0\\.0003\\)")
  expect_manual_output_match(res, "Wu-Hausman F\\(1,46\\)\\s+=\\s+15\\.9067\\s+\\(p = 0\\.0002\\)")
  expect_manual_output_match(res, "Robust score chi2\\(1\\)\\s+=\\s+2\\.10428\\s+\\(p = 0\\.1469\\)")
  expect_manual_output_match(res, "Robust regression F\\(1,46\\)\\s+=\\s+4\\.31101\\s+\\(p = 0\\.0435\\)")
})

test_that("ivregress postestimation: manual example 3 first-stage diagnostics", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)",
      "estat firststage"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "First-stage regression summary statistics")
  expect_manual_output_match(res, "hsngval\\s+0\\.6908\\s+0\\.6557\\s+0\\.5473\\s+13\\.2978\\s+0\\.0000")
  expect_manual_output_match(res, "Minimum eigenvalue statistic = 13\\.2978")
  expect_manual_output_match(res, "2SLS relative bias\\s+16\\.85\\s+10\\.27\\s+6\\.71\\s+5\\.34")
  expect_manual_output_match(res, "2SLS size of nominal 5% Wald test\\s+24\\.58\\s+13\\.96\\s+10\\.26\\s+8\\.31")
  expect_manual_output_match(res, "LIML size of nominal 5% Wald test\\s+5\\.44\\s+3\\.87\\s+3\\.30\\s+2\\.98")
})

test_that("ivregress postestimation: manual example 5 overidentification tests", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)",
      "estat overid",
      "ivregress 2sls rent pcturban (hsngval = faminc i.region), vce(robust)",
      "estat overid"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Tests of overidentifying restrictions:")
  expect_manual_output_match(res, "Sargan \\(score\\) chi2\\(3\\) =\\s+11\\.2877\\s+\\(p = 0\\.0103\\)")
  expect_manual_output_match(res, "Basmann chi2\\(3\\)\\s+=\\s+12\\.8294\\s+\\(p = 0\\.0050\\)")
  expect_manual_output_match(res, "Test of overidentifying restrictions:")
  expect_manual_output_match(res, "Score chi2\\(3\\)\\s+=\\s+6\\.8364\\s+\\(p = 0\\.0773\\)")
})

test_that("ivregress postestimation: R oracle reproduces endogeneity, first-stage, and Sargan statistics", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hsng")))

  first_stage <- lm(hsngval ~ pcturban + faminc + factor(region), data = d)
  v <- resid(first_stage)
  aux <- lm(rent ~ pcturban + hsngval + v, data = d)
  t_aux <- summary(aux)$coefficients["v", "t value"]
  expect_equal(round(t_aux^2, 4), 15.9067)

  reduced <- lm(hsngval ~ pcturban, data = d)
  rss_full <- sum(resid(first_stage)^2)
  rss_red <- sum(resid(reduced)^2)
  r2 <- summary(first_stage)$r.squared
  adj_r2 <- summary(first_stage)$adj.r.squared
  partial_r2 <- (rss_red - rss_full) / rss_red
  f_stat <- ((rss_red - rss_full) / 4) / (rss_full / 44)
  expect_equal(round(r2, 4), 0.6908)
  expect_equal(round(adj_r2, 4), 0.6557)
  expect_equal(round(partial_r2, 4), 0.5473)
  expect_equal(round(f_stat, 4), 13.2978)

  d$hvhat <- fitted(first_stage)
  b <- coef(lm(rent ~ hvhat + pcturban, data = d))
  u <- d$rent - (b[1] + b[2] * d$hsngval + b[3] * d$pcturban)
  sargan <- nrow(d) * summary(lm(u ~ pcturban + faminc + factor(region), data = d))$r.squared
  expect_equal(round(sargan, 4), 11.2877)
})
