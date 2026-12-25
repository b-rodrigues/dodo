# Stata 19 Base Reference Manual — hetoprobit
# https://www.stata.com/manuals/rhetoprobit.pdf
#
# Example 1 fits a heteroskedastic ordered probit health model on eathealth15.dta:
#   hetoprobit health age bmi i.exercise, het(age i.exercise)
#
# Example 2 predicts the probability of poor health:
#   predict pr1, pr outcome(1)
#   twoway scatter pr1 bmi, ...
#
# Example 3 obtains predictive margins and average marginal effects:
#   margins, at(age = (30(10)70)) predict(outcome(1))
#   margins, dydx(bmi) at(bmi = (20(5)35)) predict(outcome(1))
#
# Example 4 interprets the variance function using predict(sigma):
#   margins, predict(sigma) at(age = (15,85)) noatlegend

test_that("hetoprobit: manual example 1 heteroskedastic ordered probit", {
  res <- run_manual_example(
    c(
      'use "eathealth15.dta", clear',
      "hetoprobit health age bmi i.exercise, het(age i.exercise)",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_KCAT=" e(k_cat)',
      'display "E_CHI2C=" e(chi2_c)',
      'display "E_PC=" e(p_c)'
    ),
    data = "eathealth15"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Heteroskedastic ordered probit regression\\s+Number of obs = 2,009")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s+=\\s+366\\.91")
  expect_manual_output_match(res, "Log likelihood = -2708\\.5491\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "health")
  expect_manual_output_match(res, "age\\s+-\\s*\\.0083348\\s+\\.0015969\\s+-5\\.22\\s+0\\.000\\s+-\\s*\\.0114646\\s+-\\s*\\.005205")
  expect_manual_output_match(res, "bmi\\s+-\\s*\\.0564072\\s+\\.0057392\\s+-9\\.83\\s+0\\.000\\s+-\\s*\\.0676558\\s+-\\s*\\.0451586")

  expect_manual_output_match(res, "exercise")
  expect_manual_output_match(res, "Yes\\s+\\.6493794\\s+\\.0732137\\s+8\\.87\\s+0\\.000\\s+\\.5058833\\s+\\.7928755")

  expect_manual_output_match(res, "lnsigma")
  expect_manual_output_match(res, "age\\s+\\.0041401\\s+\\.0011611\\s+3\\.57\\s+0\\.000\\s+\\.0018643\\s+\\.0064159")
  expect_manual_output_match(res, "Yes\\s+-\\s*\\.0773166\\s+\\.0423038\\s+-1\\.83\\s+0\\.068\\s+-\\s*\\.1602305\\s+\\.0055973")

  expect_manual_output_match(res, "/cut1\\s+-\\s*3\\.903773\\s+\\.2913163\\s+-\\s*4\\.474742\\s+-\\s*3\\.332803")
  expect_manual_output_match(res, "/cut2\\s+-\\s*2\\.776111\\s+\\.2262442\\s+-\\s*3\\.219541\\s+-\\s*2\\.33268")
  expect_manual_output_match(res, "/cut3\\s+-\\s*1\\.576396\\s+\\.174352\\s+-\\s*1\\.918119\\s+-\\s*1\\.234672")
  expect_manual_output_match(res, "/cut4\\s+-\\s*\\.4189882\\s+\\.1524084\\s+-\\s*\\.7177031\\s+-\\s*\\.1202733")
  expect_manual_output_match(res, "LR test of lnsigma=0: chi2\\(2\\) = 16\\.84\\s+Prob > chi2 = 0\\.0002")

  expect_equal(manual_num(res, "E_N"), 2009)
  expect_equal(manual_num(res, "E_LL"), -2708.5491, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_KCAT"), 5)
})

test_that("hetoprobit: manual examples 2-4 predict and margins", {
  res <- run_manual_example(
    c(
      'use "eathealth15.dta", clear',
      "hetoprobit health age bmi i.exercise, het(age i.exercise)",
      "predict pr1, pr outcome(1)",
      'twoway scatter pr1 bmi, ytitle("Pr(poor health)") title("Effect of BMI on probability of poor health")',
      "margins, at(age = (30(10)70)) predict(outcome(1))",
      "marginsplot",
      "margins, at(age = (30(10)70))",
      "marginsplot",
      "margins, dydx(bmi) at(bmi = (20(5)35)) predict(outcome(1))",
      "margins, predict(sigma) at(age = (15,85)) noatlegend"
    ),
    data = "eathealth15"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 2,009")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Pr\\(health==1\\), predict\\(outcome\\(1\\)\\)")
  expect_manual_output_match(res, "1\\._at: age = 30")
  expect_manual_output_match(res, "5\\._at: age = 70")
  expect_manual_output_match(res, "1\\s+\\.0225765\\s+\\.0037522\\s+6\\.02\\s+0\\.000\\s+\\.0152224\\s+\\.0299306")
  expect_manual_output_match(res, "2\\s+\\.0299079\\s+\\.0038887\\s+7\\.69\\s+0\\.000\\s+\\.0222862\\s+\\.0375297")
  expect_manual_output_match(res, "3\\s+\\.0388244\\s+\\.0041936\\s+9\\.26\\s+0\\.000\\s+\\.0306051\\s+\\.0470438")
  expect_manual_output_match(res, "4\\s+\\.0494246\\s+\\.0049748\\s+9\\.93\\s+0\\.000\\s+\\.0396742\\s+\\.0591751")
  expect_manual_output_match(res, "5\\s+\\.0617532\\s+\\.0064443\\s+9\\.58\\s+0\\.000\\s+\\.0491226\\s+\\.0743839")

  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 2,009")
  expect_manual_output_match(res, "dy/dx wrt: bmi")
  expect_manual_output_match(res, "1\\._at: bmi = 20")
  expect_manual_output_match(res, "4\\._at: bmi = 35")
  expect_manual_output_match(res, "1\\s+\\.0015875\\s+\\.0001721\\s+9\\.23\\s+0\\.000\\s+\\.0012503\\s+\\.0019248")
  expect_manual_output_match(res, "2\\s+\\.0024512\\s+\\.0002665\\s+9\\.20\\s+0\\.000\\s+\\.0019288\\s+\\.0029736")
  expect_manual_output_match(res, "3\\s+\\.0036447\\s+\\.0004377\\s+8\\.33\\s+0\\.000\\s+\\.0027868\\s+\\.0045027")
  expect_manual_output_match(res, "4\\s+\\.0052124\\s+\\.0007013\\s+7\\.43\\s+0\\.000\\s+\\.0038379\\s+\\.006587")

  expect_manual_output_match(res, "Expression: Heteroskedastic standard deviation, predict\\(sigma\\)")
  expect_manual_output_match(res, "1\\s+1\\.014732\\s+\\.0320905\\s+31\\.62\\s+0\\.000\\s+\\.9518354\\s+1\\.077628")
  expect_manual_output_match(res, "2\\s+1\\.355853\\s+\\.1398144\\s+9\\.70\\s+0\\.000\\s+1\\.081822\\s+1\\.629884")
})

test_that("hetoprobit: R oracle confirms data and homoskedastic comparison log likelihood", {
  eh <- as.data.frame(haven::read_dta(manual_data_path("eathealth15")))
  d <- eh[stats::complete.cases(eh[, c("health", "age", "bmi", "exercise")]), ]
  expect_equal(nrow(d), 2009)
  expect_setequal(sort(unique(d$health)), 1:5)
  fit0 <- MASS::polr(factor(health) ~ age + bmi + factor(exercise),
                     data = d, method = "probit", Hess = TRUE)
  expect_equal(as.numeric(logLik(fit0)), -2716.9679, tolerance = 5e-4)
})
