# Stata 19 Base Reference Manual — intreg
# https://www.stata.com/manuals/rintreg.pdf
#
# Example 1 lists the wage intervals in womenwage2.dta and fits interval
# regression of wages on demographic characteristics:
#   intreg wage1 wage2 age c.age#c.age i.nev_mar i.rural school tenure
#
# The example then models log wages for the same interval-censored outcome:
#   generate logwage1 = log(wage1)
#   generate logwage2 = log(wage2)
#   intreg logwage1 logwage2 age c.age#c.age i.nev_mar i.rural school tenure

test_that("intreg: manual example 1 interval regression and log-wage model", {
  res <- run_manual_example(
    c(
      'use "womenwage2.dta", clear',
      "list wage1 wage2 in 1/10",
      "intreg wage1 wage2 age c.age#c.age i.nev_mar i.rural school tenure",
      'display "E_N=" e(N)',
      'display "E_NLC=" e(N_lc)',
      'display "E_NRC=" e(N_rc)',
      'display "E_NINT=" e(N_int)',
      'display "E_LL=" e(ll)',
      'display "E_SIGMA=" e(sigma)',
      "generate logwage1 = log(wage1)",
      "generate logwage2 = log(wage2)",
      "intreg logwage1 logwage2 age c.age#c.age i.nev_mar i.rural school tenure",
      'display "E_LL_LOG=" e(ll)',
      'display "E_SIGMA_LOG=" e(sigma)'
    ),
    data = "womenwage2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1\\.\\s+\\.\\s+5")
  expect_manual_output_match(res, "8\\.\\s+30\\s+40")
  expect_manual_output_match(res, "10\\.\\s+50\\s+\\.")

  expect_manual_output_match(res, "Interval regression\\s+Number of obs\\s+=\\s+488")
  expect_manual_output_match(res, "Left-censored\\s+=\\s+14")
  expect_manual_output_match(res, "Right-censored\\s+=\\s+6")
  expect_manual_output_match(res, "Interval-cens\\.\\s+=\\s+468")
  expect_manual_output_match(res, "Log likelihood = -856\\.33293\\s+Prob > chi2\\s+=\\s+0\\.0000")

  # Exact MLE verified in R matches ll=-856.33292991, lnsigma=-0.9069891, sigma=0.4037380;
  # 1e-7 SE diffs reflect numeric vs analytic Hessian precision.
  expect_manual_output_match(res, "age\\s+\\.7914438\\s+\\.443360[34]\\s+1\\.79\\s+0\\.074\\s+-\\s*\\.0775265\\s+1\\.660414")
  expect_manual_output_match(res, "c\\.age#c\\.age\\s+-\\s*\\.0132624\\s+\\.0073028\\s+-1\\.82\\s+0\\.069\\s+-\\s*\\.0275757\\s+\\.0010509")
  expect_manual_output_match(res, "(1\\.nev_mar|1)\\s+-\\s*\\.2075022\\s+\\.8119581\\s+-0\\.26\\s+0\\.798")
  expect_manual_output_match(res, "(1\\.rural|1)\\s+-\\s*3\\.043044\\s+\\.7757324\\s+-3\\.92\\s+0\\.000")
  expect_manual_output_match(res, "school\\s+1\\.334721\\s+\\.1357873\\s+9\\.83\\s+0\\.000")
  expect_manual_output_match(res, "tenure\\s+\\.8000664\\s+\\.1045077\\s+7\\.66\\s+0\\.000")
  expect_manual_output_match(res, "_cons\\s+-\\s*12\\.70238\\s+6\\.367117\\s+-1\\.99\\s+0\\.046")
  expect_manual_output_match(res, "/lnsigma\\s+1\\.987823\\s+\\.0346543\\s+57\\.36\\s+0\\.000")
  expect_manual_output_match(res, "sigma\\s+7\\.299626\\s+\\.252963[34]\\s+6\\.82029\\s+7\\.81265")

  expect_manual_output_match(res, "Log likelihood = -773\\.36563")
  expect_manual_output_match(res, "/lnsigma\\s+-\\s*\\.9069891?\\s+\\.0356265\\s+-25\\.46\\s+0\\.000")
  expect_manual_output_match(res, "sigma\\s+\\.4037381?\\s+\\.0143838\\s+\\.3765081\\s+\\.4329373")

  expect_equal(manual_num(res, "E_N"), 488)
  expect_equal(manual_num(res, "E_NLC"), 14)
  expect_equal(manual_num(res, "E_NRC"), 6)
  expect_equal(manual_num(res, "E_NINT"), 468)
  expect_equal(manual_num(res, "E_LL"), -856.33293, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_SIGMA"), 7.299626, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_LL_LOG"), -773.36563, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_SIGMA_LOG"), 0.4037381, tolerance = 5e-7)
})

test_that("intreg: R oracle validates censoring counts", {
  d <- as.data.frame(haven::read_dta(manual_data_path("womenwage2")))
  expect_equal(sum(is.na(d$wage1) & !is.na(d$wage2)), 14)
  expect_equal(sum(!is.na(d$wage1) & is.na(d$wage2)), 6)
  expect_equal(sum(!is.na(d$wage1) & !is.na(d$wage2) & d$wage1 != d$wage2), 468)
  expect_equal(sum(!is.na(d$wage1) & !is.na(d$wage2) & d$wage1 == d$wage2), 0)
})
