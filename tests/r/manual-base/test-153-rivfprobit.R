# Stata 19 Base Reference Manual — ivfprobit
# https://www.stata.com/manuals/rivfprobit.pdf
#
# Example 1 fits a fractional probit model with an endogenous regressor on
# 401k.dta:
#   ivfprobit prate c.ltotemp##c.ltotemp i.sole (mrate = c.age##c.age)

test_that("ivfprobit: manual example 1 fractional probit with endogenous mrate", {
  res <- run_manual_example(
    c(
      'use "401k.dta", clear',
      "ivfprobit prate c.ltotemp##c.ltotemp i.sole (mrate = c.age##c.age)",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_CHI2EXOG=" e(chi2_exog)',
      'display "E_PEXOG=" e(p_exog)'
    ),
    data = "401k"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Fractional probit model with endogenous regressors")
  expect_manual_output_match(res, "Number of obs = 4,075")
  expect_manual_output_match(res, "Wald chi2\\(4\\) = 907\\.06")
  expect_manual_output_match(res, "Log pseudolikelihood = -3712\\.4767\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "mrate\\s+1\\.907922\\s+\\.0946094\\s+20\\.17\\s+0\\.000\\s+1\\.722491\\s+2\\.093353")
  expect_manual_output_match(res, "ltotemp\\s+-\\s*\\.4229273\\s+\\.0744177\\s+-5\\.68\\s+0\\.000\\s+-\\s*\\.5687833\\s+-\\s*\\.2770713")
  expect_manual_output_match(res, "c\\.ltotemp\\s+\\.0217492\\s+\\.0046476\\s+4\\.68\\s+0\\.000\\s+\\.01264\\s+\\.0308583")
  expect_manual_output_match(res, "Only plan\\s+-\\s*\\.1733119\\s+\\.0366136\\s+-4\\.73\\s+0\\.000\\s+-\\s*\\.2450733\\s+-\\s*\\.1015504")
  expect_manual_output_match(res, "_cons\\s+1\\.904103\\s+\\.3199032\\s+5\\.95\\s+0\\.000\\s+1\\.277104\\s+2\\.531102")

  expect_manual_output_match(res, "corr\\(e\\.mrate,")
  expect_manual_output_match(res, "e\\.prate\\)\\s+-\\s*\\.5690386\\s+\\.0431738\\s+-\\s*\\.6476498\\s+-\\s*\\.4784406")
  expect_manual_output_match(res, "sd\\(e\\.mrate\\)\\s+\\.3989664\\s+\\.0061807\\s+\\.3870345\\s+\\.4112661")
  expect_manual_output_match(res, "Wald test of exogeneity: chi2\\(1\\) = 102\\.40\\s+Prob > chi2 = 0\\.0000")
  expect_manual_output_match(res, "Endogenous: mrate")
  expect_manual_output_match(res, "Exogenous: ltotemp c\\.ltotemp#c\\.ltotemp 1\\.sole age c\\.age#c\\.age")

  expect_equal(manual_num(res, "E_N"), 4075)
  expect_equal(manual_num(res, "E_LL"), -3712.4767, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_CHI2"), 907.06, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_CHI2EXOG"), 102.40, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_PEXOG"), 0, tolerance = 5e-5)
})

test_that("ivfprobit: R oracle validates 401k outcome bounds and corner mass", {
  d <- as.data.frame(haven::read_dta(manual_data_path("401k")))
  expect_equal(dim(d), c(4075, 10))
  expect_true(all(d$prate >= 0 & d$prate <= 1))
  expect_equal(sum(d$prate == 1), 1351)
  expect_true(all(c("prate", "ltotemp", "sole", "mrate", "age") %in% names(d)))
})
