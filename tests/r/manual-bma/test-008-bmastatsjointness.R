# Stata 19 Bayesian Model Averaging Reference Manual — bmastats jointness
# https://www.stata.com/manuals/bmabmastatsjointness.pdf
#
# Example 1: Jointness of growth determinants
#   use econgrowth, clear
#   bmaregress gdpgrowth abslat-yrsopen, mprior(uniform) mcmcsize(50000) rseed(18)
#   bmastats jointness polrights civllib
#   bmastats jointness gdp60 confucian lifeexp, dweeks
#   bmastats jointness confucian gdp60, dweeks

test_that("BMA manual 008 bmastats jointness: jointness measures match manual", {
  res <- run_manual_example(
    c(
      'use "econgrowth.dta", clear',
      "bmaregress gdpgrowth abslat-yrsopen, mprior(uniform) mcmcsize(50000) rseed(18)",
      "bmastats jointness polrights civllib",
      'display "J_DW=" %16.12g r(dw)',
      'display "J_LS1=" %16.12g r(ls1)',
      'display "J_LS2=" %16.12g r(ls2)',
      'display "J_YQ=" %16.12g r(yq)',
      'display "J_PMPTYPE=" r(pmptype)',
      'display "J_VARNAMES=" r(varnames)',
      "bmastats jointness gdp60 confucian lifeexp, dweeks",
      "bmastats jointness confucian gdp60, dweeks",
      'display "J2_DW=" %16.12g r(dw)',
      'display "J2_P00=" %16.12g r(p00)',
      'display "J2_P01=" %16.12g r(p01)',
      'display "J2_P10=" %16.12g r(p10)',
      'display "J2_P11=" %16.12g r(p11)',
      'display "J2_PMPTYPE=" r(pmptype)'
    ),
    data = "econgrowth"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging\\s+No\\. of obs\\s+=\\s+72")
  expect_manual_output_match(res, "No\\. of predictors\\s+=\\s+41")
  expect_manual_output_match(res, "MC3 sampling")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+6,394")
  expect_manual_output_match(res, "Acceptance rate\\s+=\\s+0\\.1720")
  expect_manual_output_match(res, "g: Benchmark, g = 1,681")
  expect_manual_output_match(res, "Sampling correlation = 0\\.7884")

  expect_manual_output_match(res, "Computing model probabilities \\.\\.\\.")
  expect_manual_output_match(res, "Variables: polrights civllib")
  expect_manual_output_match(res, "Doppelhofer-\\s*Weeks\\s+-2\\.994163")
  expect_manual_output_match(res, "Ley-\\s*Steel type 1\\s+\\.0013503")
  expect_manual_output_match(res, "Ley-\\s*Steel type 2\\s+\\.0013522")
  expect_manual_output_match(res, "Yule.s Q\\s+-\\.9046195")
  expect_manual_output_match(res, "Using analytical PMPs")

  expect_manual_num_approx(res, "J_DW", -2.994163, tol = 1e-5)
  expect_manual_num_approx(res, "J_LS1", 0.0013503, tol = 1e-7)
  expect_manual_num_approx(res, "J_LS2", 0.0013522, tol = 1e-7)
  expect_manual_num_approx(res, "J_YQ", -0.9046195, tol = 1e-6)
  expect_equal(manual_tag(res, "J_PMPTYPE"), "analytical")
  expect_equal(manual_tag(res, "J_VARNAMES"), "polrights civllib")

  expect_manual_output_match(res, "Doppelhofer-\\s*Weeks jointness")
  expect_manual_output_match(res, "gdp60\\s+\\.\\s+\\.\\s+7\\.073402")
  expect_manual_output_match(res, "confucian\\s+\\.\\s+\\.\\s+3\\.076793")
  expect_manual_output_match(res, "lifeexp\\s+7\\.073402\\s+3\\.076793\\s+\\.")

  expect_manual_output_match(res, "Variables: confucian gdp60")
  expect_manual_output_match(res, "Some measures are")
  expect_true(is.na(manual_num(res, "J2_DW")))
  expect_manual_num_approx(res, "J2_P00", 0, tol = 1e-8)
  expect_manual_num_approx(res, "J2_P01", 0.00070228, tol = 1e-7)
  expect_manual_num_approx(res, "J2_P10", 0.00031608, tol = 1e-7)
  expect_manual_num_approx(res, "J2_P11", 0.99898164, tol = 1e-7)
  expect_equal(manual_tag(res, "J2_PMPTYPE"), "analytical")
})
