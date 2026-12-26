# Stata 19 Base Reference Manual — ivtobit
# https://www.stata.com/manuals/rivtobit.pdf
#
# Example 1 fits a right-censored (ul(12)) Tobit model with endogenous
# hstudy on fictional social-media hours data:
#   ivtobit hsocial i.sphone i.computer i.year (hstudy = tvhours i.pedu), ul(12)

test_that("ivtobit: manual example 1 estimation and parameter interpretation", {
  res <- run_manual_example(
    c(
      'use "smedia.dta", clear',
      "ivtobit hsocial i.sphone i.computer i.year (hstudy = tvhours i.pedu), ul(12)"
    ),
    data = "smedia"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Tobit model with endogenous regressors\\s+Number of obs\\s+=\\s+1,324")
  expect_manual_output_match(res, "Uncensored =\\s+928")
  expect_manual_output_match(res, "Limits: Lower = -inf\\s+Left-censored =\\s+0")
  expect_manual_output_match(res, "Upper =\\s+12\\s+Right-censored =\\s+396")
  expect_manual_output_match(res, "Wald chi2\\(6\\)\\s+=\\s+11610\\.73")
  expect_manual_output_match(res, "Log likelihood =\\s+-3172\\.856")

  # Approx (1e-6): last-digit MLE rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*hstudy\\s+", c(-0.9610518, 0.0327204, -29.37, 0.000, -1.025183, -0.8969211), tol = 1e-5)
  expect_manual_output_match(res, "1\\.sphone\\s+6\\.041781\\s+\\.0625236\\s+96\\.63\\s+0\\.000\\s+5\\.919237\\s+6\\.164325")
  expect_manual_output_match(res, "1\\.computer\\s+2\\.51903\\s+\\.0629128\\s+40\\.04\\s+0\\.000\\s+2\\.395723\\s+2\\.642337")
  expect_manual_output_match(res, "2\\s+\\.4439009\\s+\\.0802309\\s+5\\.53\\s+0\\.000\\s+\\.2866513\\s+\\.6011505")
  expect_manual_output_match(res, "3\\s+\\.8574705\\s+\\.080476\\s+10\\.65\\s+0\\.000\\s+\\.6997404\\s+1\\.015201")
  expect_manual_output_match(res, "4\\s+1\\.478215\\s+\\.0816582\\s+18\\.10\\s+0\\.000\\s+1\\.318168\\s+1\\.638262")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(8.955813, 0.2069144, 43.28, 0.000, 8.550268, 9.361357), tol = 1e-5)

  expect_manual_row_approx(res, "e\\.hsocial\\)\\s+", c(0.4667975, 0.0340342, 0.3975006, 0.5308), tol = 1e-5, label = "corr")
  expect_manual_output_match(res, "sd\\(e\\.hsocial\\)\\s+\\.9709836\\s+\\.0266364")
  expect_manual_row_approx(res, "sd\\(e\\.hstudy\\)\\s+", c(0.9701792, 0.0188547), tol = 1e-5)
  expect_manual_output_match(res, "Wald test of exogeneity \\(corr = 0\\): chi2\\(1\\) = 135\\.19\\s+Prob > chi2 = 0\\.0000")
  expect_manual_output_match(res, "Endogenous: hstudy")
  expect_manual_output_match(res, "Exogenous: 1\\.sphone 1\\.computer 2\\.year 3\\.year 4\\.year tvhours 2\\.pedu 3\\.pedu")
})

test_that("ivtobit: R oracle validates censoring counts and covariate totals", {
  d <- as.data.frame(haven::read_dta(manual_data_path("smedia")))
  expect_equal(dim(d), c(1324L, 7L))
  expect_equal(sum(d$hsocial < 12), 928)
  expect_equal(sum(d$hsocial >= 12), 396)
  expect_equal(max(d$hsocial), 12)
  expect_equal(sum(d$sphone), 934)
  expect_equal(sum(d$computer), 761)
  expect_equal(sum(d$year), 3322)
  expect_equal(sum(d$tvhours), 18664.5)
  expect_equal(sum(d$pedu), 2185)
  expect_equal(as.integer(table(d$sphone)), c(390L, 934L))
  expect_equal(as.integer(table(d$computer)), c(563L, 761L))
})
