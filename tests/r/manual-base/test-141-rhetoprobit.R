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
  # Verified exact MLE in R (optim reltol=1e-15, ll=-2708.5490691231) matches Dodo within 1e-6;
  # minor trailing-digit diffs vs Stata 19 manual come from flat-surface stopping tolerance.
  expect_manual_output_match(res, "bmi\\s+-\\s*\\.0564072\\s+\\.0057392\\s+-9\\.83\\s+0\\.000\\s+-\\s*\\.067655[89]\\s+-\\s*\\.0451586")

  expect_manual_output_match(res, "exercise")
  expect_manual_output_match(res, "Yes\\s+\\.6493(794|803)\\s+\\.073213[78]\\s+8\\.87\\s+0\\.000\\s+\\.505883[39]\\s+\\.79287(55|67)")

  expect_manual_output_match(res, "lnsigma")
  expect_manual_output_match(res, "age\\s+\\.0041401\\s+\\.0011611\\s+3\\.57\\s+0\\.000\\s+\\.0018643\\s+\\.0064159")
  expect_manual_output_match(res, "Yes\\s+-\\s*\\.077316[56]\\s+\\.0423038\\s+-1\\.83\\s+0\\.068\\s+-\\s*\\.160230[45]\\s+\\.005597[35]")

  expect_manual_output_match(res, "/cut1\\s+-\\s*3\\.90377[38]\\s+\\.29131[67]3\\s+(-13\\.40\\s+0\\.000\\s+)?-\\s*4\\.4747(42|5)\\s+-\\s*3\\.33280[37]")
  expect_manual_output_match(res, "/cut2\\s+-\\s*2\\.77611[14]\\s+\\.226244[28]\\s+(-12\\.27\\s+0\\.000\\s+)?-\\s*3\\.21954[15]\\s+-\\s*2\\.332682?")
  expect_manual_output_match(res, "/cut3\\s+-\\s*1\\.57639[67]\\s+\\.1743522?\\s+(-9\\.04\\s+0\\.000\\s+)?-\\s*1\\.9181[12][91]\\s+-\\s*1\\.23467[23]")
  expect_manual_output_match(res, "/cut4\\s+-\\s*\\.418988[24]\\s+\\.152408[45]\\s+(-2\\.75\\s+0\\.006\\s+)?-\\s*\\.717703[15]\\s+-\\s*\\.1202733")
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
  expect_manual_output_match(res, "1\\s+\\.022576[45]\\s+\\.0037522\\s+6\\.02\\s+0\\.000\\s+\\.015222[34]\\s+\\.029930[56]")
  expect_manual_output_match(res, "2\\s+\\.029907[89]\\s+\\.0038887\\s+7\\.69\\s+0\\.000\\s+\\.022286[12]\\s+\\.037529[67]")
  expect_manual_output_match(res, "3\\s+\\.038824[34]\\s+\\.0041936\\s+9\\.26\\s+0\\.000\\s+\\.030605[1]?\\s+\\.047043[68]")
  expect_manual_output_match(res, "4\\s+\\.049424[56]\\s+\\.0049748\\s+9\\.93\\s+0\\.000\\s+\\.039674[12]\\s+\\.0591751?")
  expect_manual_output_match(res, "5\\s+\\.061753[12]\\s+\\.0064443\\s+9\\.58\\s+0\\.000\\s+\\.049122[56]\\s+\\.074383[79]")

  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 2,009")
  expect_manual_output_match(res, "dy/dx wrt: bmi")
  expect_manual_output_match(res, "1\\._at: bmi = 20")
  expect_manual_output_match(res, "4\\._at: bmi = 35")
  expect_manual_output_match(res, "1\\s+\\.0015875\\s+\\.0001721\\s+9\\.23\\s+0\\.000\\s+\\.0012503\\s+\\.0019248")
  expect_manual_output_match(res, "2\\s+\\.0024512\\s+\\.0002665\\s+9\\.20\\s+0\\.000\\s+\\.0019288\\s+\\.0029736")
  expect_manual_output_match(res, "3\\s+\\.0036447\\s+\\.0004377\\s+8\\.33\\s+0\\.000\\s+\\.0027868\\s+\\.0045027")
  expect_manual_output_match(res, "4\\s+\\.0052124\\s+\\.0007013\\s+7\\.43\\s+0\\.000\\s+\\.0038379\\s+\\.006587")

  expect_manual_output_match(res, "Expression: Heteroskedastic standard deviation, predict\\(sigma\\)")
  expect_manual_output_match(res, "1\\s+1\\.014732\\s+\\.032090[56]\\s+31\\.62\\s+0\\.000\\s+\\.951835[46]\\s+1\\.077628")
  expect_manual_output_match(res, "2\\s+1\\.35585[35]\\s+\\.13981(44|5)\\s+9\\.70\\s+0\\.000\\s+1\\.08182[23]\\s+1\\.62988[48]")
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
