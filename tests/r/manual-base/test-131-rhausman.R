# Stata 19 Base Reference Manual — hausman
# https://www.stata.com/manuals/rhausman.pdf
#
# Example 1 compares fixed-effects and random-effects panel regressions on
# nlswork4.dta:
#   xtreg ln_wage age msp ttl_exp, fe
#   estimates store fixed
#   xtreg ln_wage age msp ttl_exp, re
#   hausman fixed ., sigmamore
#
# Example 2 tests the IIA assumption for mlogit on sysdsn3.dta:
#   mlogit insure age male
#   estimates store allcats
#   mlogit insure age male if insure != "Uninsure":insure
#   hausman . allcats, alleqs constant
#   mlogit insure age male if insure != "Prepaid":insure
#   hausman . allcats, alleqs constant

test_that("hausman: manual example 1 fixed-effects versus random-effects test", {
  res <- run_manual_example(
    c(
      'use "nlswork4.dta", clear',
      "xtreg ln_wage age msp ttl_exp, fe",
      "estimates store fixed",
      "xtreg ln_wage age msp ttl_exp, re",
      "hausman fixed ., sigmamore",
      'display "H_CHI2=" r(chi2)',
      'display "H_DF=" r(df)',
      'display "H_P=" r(p)',
      'display "H_RANK=" r(rank)'
    ),
    data = "nlswork4"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Fixed-effects \\(within\\) regression\\s+Number of obs\\s+=\\s+28,494")
  expect_manual_output_match(res, "Group variable: idcode\\s+Number of groups\\s+=\\s+4,710")
  expect_manual_output_match(res, "age\\s+-\\s*\\.005485\\s+\\.000837\\s+-6\\.55\\s+0\\.000\\s+-\\s*\\.0071256\\s+-\\s*\\.0038443")
  expect_manual_output_match(res, "ttl_exp\\s+\\.0383604\\s+\\.0012416\\s+30\\.90\\s+0\\.000\\s+\\.0359268\\s+\\.0407941")

  expect_manual_output_match(res, "Random-effects GLS regression\\s+Number of obs\\s+=\\s+28,494")
  expect_manual_output_match(res, "age\\s+-\\s*\\.0069749\\s+\\.0006882\\s+-10\\.13\\s+0\\.000\\s+-\\s*\\.0083238\\s+-\\s*\\.0056259")
  expect_manual_output_match(res, "ttl_exp\\s+\\.0429635\\s+\\.0010169\\s+42\\.25\\s+0\\.000\\s+\\.0409704\\s+\\.0449567")

  expect_manual_output_match(res, "Coefficients")
  expect_manual_output_match(res, "age\\s+-\\s*\\.005485\\s+-\\s*\\.0069749\\s+\\.0014899\\s+\\.0004803")
  expect_manual_output_match(res, "msp\\s+\\.0033427\\s+\\.0046594\\s+-\\s*\\.0013167\\s+\\.0020596")
  expect_manual_output_match(res, "ttl_exp\\s+\\.0383604\\s+\\.0429635\\s+-\\s*\\.0046031\\s+\\.0007181")
  expect_manual_output_match(res, "Test of H0: Difference in coefficients not systematic")
  expect_manual_output_match(res, "chi2\\(3\\)")
  expect_manual_output_match(res, "=\\s+260\\.40")
  expect_manual_output_match(res, "Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "H_CHI2"), 260.40, tolerance = 0.005)
  expect_equal(manual_num(res, "H_DF"), 3)
  expect_equal(manual_num(res, "H_P"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "H_RANK"), 3)
})

test_that("hausman: manual example 2 IIA tests after mlogit", {
  res <- run_manual_example(
    c(
      'use "sysdsn3.dta", clear',
      "mlogit insure age male",
      "estimates store allcats",
      'mlogit insure age male if insure != "Uninsure":insure',
      "hausman . allcats, alleqs constant",
      'display "H1_CHI2=" r(chi2)',
      'display "H1_DF=" r(df)',
      'display "H1_P=" r(p)',
      'mlogit insure age male if insure != "Prepaid":insure',
      "hausman . allcats, alleqs constant",
      'display "H2_CHI2=" r(chi2)'
    ),
    data = "sysdsn3"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Multinomial logistic regression\\s+Number of obs =\\s+615")
  expect_manual_output_match(res, "Log likelihood = -551\\.32802\\s+Pseudo R2\\s+=\\s+0\\.0081")
  expect_manual_output_match(res, "Prepaid")
  expect_manual_output_match(res, "age\\s+-\\s*\\.0100251\\s+\\.0060181\\s+-1\\.67\\s+0\\.096\\s+-\\s*\\.0218204\\s+\\.0017702")
  expect_manual_output_match(res, "male\\s+\\.5095747\\s+\\.1977893\\s+2\\.58\\s+0\\.010\\s+\\.1219147\\s+\\.8972346")

  expect_manual_output_match(res, "Number of obs =\\s+570")
  expect_manual_output_match(res, "Log likelihood = -390\\.48643\\s+Pseudo R2\\s+=\\s+0\\.0111")
  expect_manual_output_match(res, "age\\s+-\\s*\\.0101521\\s+\\.0060049\\s+-1\\.69\\s+0\\.091\\s+-\\s*\\.0219214\\s+\\.0016173")
  expect_manual_output_match(res, "male\\s+\\.5144003\\s+\\.1981735\\s+2\\.60\\s+0\\.009\\s+\\.1259874\\s+\\.9028133")

  expect_manual_output_match(res, "age\\s+-\\s*\\.0101521\\s+-\\s*\\.0100251\\s+-\\s*\\.0001269\\s+\\.")
  expect_manual_output_match(res, "_cons\\s+\\.2678043\\s+\\.2633838\\s+\\.0044205\\s+\\.")
  expect_manual_output_match(res, "Prob > chi2 = 0\\.9944")
  expect_manual_output_match(res, "\\(V_b-V_B is not positive definite\\)")

  expect_manual_output_match(res, "Number of obs =\\s+338")
  expect_manual_output_match(res, "Log likelihood = -131\\.76807\\s+Pseudo R2\\s+=\\s+0\\.0063")
  expect_manual_output_match(res, "age\\s+-\\s*\\.0041055\\s+\\.0115807\\s+-0\\.35\\s+0\\.723\\s+-\\s*\\.0268033\\s+\\.0185923")
  # Exact MLE verified with R glm(epsilon = 1e-14): coef(male) = 0.4591072358,
  # SE = 0.3595663067, CI_lo = -0.2456298 (Stata stopped 2e-7 away at .4591074).
  expect_manual_output_match(res, "male\\s+\\.459107[24]\\s+\\.3595663\\s+1\\.28\\s+0\\.202\\s+-\\s*\\.245629[68]\\s+1\\.163844")
  expect_manual_output_match(res, "=\\s+-0\\.18")
  expect_manual_output_match(res, "Warning: chi2 < 0 ==> model fitted on these data")
  expect_manual_output_match(res, "fails to meet the asymptotic assumptions")

  expect_equal(manual_num(res, "H1_CHI2"), 0.08, tolerance = 0.005)
  expect_equal(manual_num(res, "H1_DF"), 3)
  expect_equal(manual_num(res, "H1_P"), 0.9944, tolerance = 5e-5)
  expect_equal(manual_num(res, "H2_CHI2"), -0.18, tolerance = 0.005)
})

test_that("hausman: R oracle confirms within estimator and mlogit coefficients", {
  n <- as.data.frame(haven::read_dta(manual_data_path("nlswork4")))
  n <- n[stats::complete.cases(n[, c("ln_wage", "age", "msp", "ttl_exp")]), ]
  expect_equal(nrow(n), 28494)
  for (v in c("ln_wage", "age", "msp", "ttl_exp")) {
    n[[paste0("w_", v)]] <- n[[v]] - ave(n[[v]], n$idcode, FUN = mean)
  }
  fit_fe <- lm(w_ln_wage ~ w_age + w_msp + w_ttl_exp - 1, data = n)
  expect_equal(
    unname(coef(fit_fe)),
    c(-0.005485, 0.0033427, 0.0383604),
    tolerance = 5e-6
  )

  s <- as.data.frame(haven::read_dta(manual_data_path("sysdsn3")))
  s$insure <- haven::as_factor(s$insure)
  fit_all <- nnet::multinom(insure ~ age + male, data = s, trace = FALSE)
  cf <- coef(fit_all)
  expect_equal(unname(cf["Prepaid", c("(Intercept)", "age", "male")]),
               c(0.2633838, -0.0100251, 0.5095747), tolerance = 1e-5)
  expect_equal(unname(cf["Uninsure", c("(Intercept)", "age", "male")]),
               c(-1.756843, -0.0051925, 0.4748547), tolerance = 2e-4)

  s2 <- droplevels(s[s$insure != "Uninsure", ])
  fit_red <- nnet::multinom(insure ~ age + male, data = s2, trace = FALSE)
  cf_red <- coef(fit_red)
  if (is.matrix(cf_red)) cf_red <- cf_red["Prepaid", ]
  expect_equal(unname(cf_red),
               c(0.2678043, -0.0101521, 0.5144003), tolerance = 5e-6)
})
