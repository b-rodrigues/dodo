# Stata 19 Base Reference Manual — ivprobit
# https://www.stata.com/manuals/rivprobit.pdf
#
# Example 1 fits the maximum-likelihood probit model with endogenous
# household income on laborsup.dta:
#   ivprobit fem_work fem_educ kids (other_inc = male_educ)
#
# Example 2 refits the same model with Newey's two-step estimator:
#   ivprobit fem_work fem_educ kids (other_inc = male_educ), twostep

test_that("ivprobit: manual example 1 maximum-likelihood probit with endogenous regressor", {
  res <- run_manual_example(
    c(
      'use "laborsup.dta", clear',
      "ivprobit fem_work fem_educ kids (other_inc = male_educ)",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_CHI2EXOG=" e(chi2_exog)',
      'display "E_PEXOG=" e(p_exog)'
    ),
    data = "laborsup"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Probit model with endogenous regressors\\s+Number of obs\\s+=\\s+500")
  expect_manual_output_match(res, "Wald chi2\\(3\\) = 163\\.88")
  expect_manual_output_match(res, "Log likelihood = -2368\\.2062\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "other_inc\\s+-\\s*\\.0542756\\s+\\.0060854\\s+-8\\.92\\s+0\\.000\\s+-\\s*\\.0662028\\s+-\\s*\\.0423485")
  expect_manual_output_match(res, "fem_educ\\s+\\.211111\\s+\\.0268648\\s+7\\.86\\s+0\\.000\\s+\\.1584569\\s+\\.2637651")
  expect_manual_output_match(res, "kids\\s+-\\s*\\.1820929\\s+\\.0478267\\s+-3\\.81\\s+0\\.000\\s+-\\s*\\.2758315\\s+-\\s*\\.0883542")
  expect_manual_output_match(res, "_cons\\s+\\.3672086\\s+\\.4480724\\s+0\\.82\\s+0\\.412\\s+-\\s*\\.5109971\\s+1\\.245414")
  expect_manual_output_match(res, "corr\\(e\\.othe~c,")
  expect_manual_output_match(res, "e\\.fem_work\\)\\s+\\.3720375\\s+\\.1300518\\s+\\.0946562\\s+\\.5958136")
  expect_manual_output_match(res, "sd\\(e\\.other_~c\\)\\s+16\\.66621\\s+\\.5270318\\s+15\\.66461\\s+17\\.73186")
  expect_manual_output_match(res, "Wald test of exogeneity \\(corr = 0\\): chi2\\(1\\) = 6\\.70\\s+Prob > chi2 = 0\\.0096")
  expect_manual_output_match(res, "Endogenous: other_inc")
  expect_manual_output_match(res, "Exogenous: fem_educ kids male_educ")

  expect_equal(manual_num(res, "E_N"), 500)
  expect_equal(manual_num(res, "E_LL"), -2368.2062, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_CHI2"), 163.88, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_CHI2EXOG"), 6.70, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_PEXOG"), 0.0096, tolerance = 5e-5)
})

test_that("ivprobit: manual example 2 Newey two-step estimator", {
  res <- run_manual_example(
    c(
      'use "laborsup.dta", clear',
      "ivprobit fem_work fem_educ kids (other_inc = male_educ), twostep",
      'display "E_N=" e(N)',
      'display "E_CHI2=" e(chi2)',
      'display "E_CHI2EXOG=" e(chi2_exog)'
    ),
    data = "laborsup"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Two-step probit with endogenous regressors")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+500")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s+=\\s+93\\.97")
  expect_manual_output_match(res, "Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "other_inc\\s+-\\s*\\.058473\\s+\\.0093364\\s+-6\\.26\\s+0\\.000\\s+-\\s*\\.0767719\\s+-\\s*\\.040174")
  expect_manual_output_match(res, "fem_educ\\s+\\.227437\\s+\\.0281628\\s+8\\.08\\s+0\\.000\\s+\\.1722389\\s+\\.282635")
  expect_manual_output_match(res, "kids\\s+-\\s*\\.1961748\\s+\\.0496323\\s+-3\\.95\\s+0\\.000\\s+-\\s*\\.2934522\\s+-\\s*\\.0988973")
  expect_manual_output_match(res, "_cons\\s+\\.3956061\\s+\\.4982649\\s+0\\.79\\s+0\\.427\\s+-\\s*\\.5809752\\s+1\\.372187")
  expect_manual_output_match(res, "Wald test of exogeneity: chi2\\(1\\) = 6\\.50\\s+Prob > chi2 = 0\\.0108")

  expect_equal(manual_num(res, "E_N"), 500)
  expect_equal(manual_num(res, "E_CHI2"), 93.97, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_CHI2EXOG"), 6.50, tolerance = 5e-3)
})

test_that("ivprobit: R oracle validates labor-supply outcome and covariates", {
  d <- as.data.frame(haven::read_dta(manual_data_path("laborsup")))
  expect_equal(dim(d), c(500, 6))
  expect_true(all(d$fem_work %in% c(0, 1)))
  expect_equal(sum(d$fem_work == 1), 228)
  expect_equal(sum(d$fem_work == 0), 272)
  expect_equal(mean(d$other_inc), 49.60234, tolerance = 5e-6)
  expect_equal(mean(d$fem_educ), 12.046, tolerance = 5e-6)
  expect_true(all(c("fem_educ", "male_educ", "kids", "other_inc", "fem_work") %in% names(d)))
})
