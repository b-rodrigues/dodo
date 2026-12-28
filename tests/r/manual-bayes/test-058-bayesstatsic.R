# Stata 19 Bayesian Analysis Reference Manual — bayesstats ic
# https://www.stata.com/manuals/bayesbayesstatsic.pdf
#
# Example 1: Comparing models with different priors
#   use auto, clear
#   set seed 14
#   bayesmh mpg, likelihood(normal(30))
#       prior({mpg:_cons}, uniform(-10, 10))
#       initial({mpg:_cons} 2) saving(uniform1_simdata)
#   estimates store uniform1
#   set seed 14
#   bayesmh mpg, likelihood(normal(30))
#       prior({mpg:_cons}, uniform(10, 30))
#       initial({mpg:_cons} 20) saving(uniform2_simdata)
#   estimates store uniform2
#   set seed 14
#   bayesmh mpg, likelihood(normal(30))
#       prior({mpg:_cons}, normal(30)) saving(normal_simdata)
#   estimates store normal
#   bayesstats ic uniform1 uniform2 normal, basemodel(normal)
#   bayesstats ic uniform1 uniform2 normal, basemodel(normal) bayesfactor
# The manual reports DIC/log(ML)/log(BF) 785.8891/-397.4298/-153.2635 for
# uniform1, 471.1909/-237.0858/7.080404 for uniform2, and 471.3905/-244.1662/.
# for normal.

test_that("Bayesian manual 058 bayesstatsic: DIC, log ML, and Bayes factors are reported", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 14",
      "bayesmh mpg, likelihood(normal(30)) ///",
      "  prior({mpg:_cons}, uniform(-10, 10)) ///",
      "  initial({mpg:_cons} 2) saving(uniform1_simdata)",
      "estimates store uniform1",
      "set seed 14",
      "bayesmh mpg, likelihood(normal(30)) ///",
      "  prior({mpg:_cons}, uniform(10, 30)) ///",
      "  initial({mpg:_cons} 20) saving(uniform2_simdata)",
      "estimates store uniform2",
      "set seed 14",
      "bayesmh mpg, likelihood(normal(30)) ///",
      "  prior({mpg:_cons}, normal(30)) saving(normal_simdata)",
      "estimates store normal",
      "bayesstats ic uniform1 uniform2 normal, basemodel(normal)",
      'display "IC_ROWS=" rowsof(r(ic))',
      'display "IC_COLS=" colsof(r(ic))',
      'display "IC_NAMES=" r(names)',
      'display "IC_BASE=" r(basemodel)',
      'display "IC_BF=" r(bayesfactor)',
      'display "IC_MLMETHOD=" r(marglmethod)',
      'display "IC_DIC1=" r(ic)[1,1]',
      'display "IC_LML1=" r(ic)[1,2]',
      'display "IC_LOGBF1=" r(ic)[1,3]',
      'display "IC_DIC2=" r(ic)[2,1]',
      'display "IC_LML2=" r(ic)[2,2]',
      'display "IC_LOGBF2=" r(ic)[2,3]',
      'display "IC_DIC3=" r(ic)[3,1]',
      'display "IC_LML3=" r(ic)[3,2]',
      'display "IC_LOGBF3=" r(ic)[3,3]',
      "bayesstats ic uniform1 uniform2 normal, basemodel(normal) bayesfactor",
      'display "IC_BF2=" r(bayesfactor)',
      'display "IC2_ROWS=" rowsof(r(ic))',
      'display "IC2_COLS=" colsof(r(ic))',
      'display "IC_BFVAL1=" r(ic)[1,3]',
      'display "IC_BFVAL2=" r(ic)[2,3]',
      'display "IC_BFVAL3=" r(ic)[3,3]'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "Bayesian information criteria")
  expect_manual_output_match(res, "DIC\\s+log\\(ML\\)\\s+log\\(BF\\)")
  expect_manual_output_match(res, "^\\s*uniform1\\s*(?:[|│]\\s*)?[-.0-9]")
  expect_manual_output_match(res, "^\\s*uniform2\\s*(?:[|│]\\s*)?[-.0-9]")
  expect_manual_output_match(res, "^\\s*normal\\s*(?:[|│]\\s*)?[-.0-9]")
  expect_manual_output_match(res, "Marginal likelihood \\(ML\\) is computed")
  expect_manual_output_match(res, "Laplace(?:--|–|-\\s*)Metropolis approximation")
  expect_manual_output_match(res, "DIC\\s+log\\(ML\\)\\s+BF")
  expect_equal(manual_num(res, "IC_ROWS"), 3)
  expect_equal(manual_num(res, "IC_COLS"), 3)
  expect_true(grepl("uniform1", manual_tag(res, "IC_NAMES")))
  expect_true(grepl("uniform2", manual_tag(res, "IC_NAMES")))
  expect_true(grepl("normal", manual_tag(res, "IC_NAMES")))
  expect_equal(manual_tag(res, "IC_BASE"), "normal")
  expect_equal(manual_num(res, "IC_BF"), 0)
  expect_equal(manual_tag(res, "IC_MLMETHOD"), "lmetropolis")
  expect_manual_num_approx(res, "IC_DIC1", 785.8891, tol = 1.0)
  expect_manual_num_approx(res, "IC_LML1", -397.4298, tol = 1.0)
  expect_manual_num_approx(res, "IC_LOGBF1", -153.2635, tol = 1.0)
  expect_manual_num_approx(res, "IC_DIC2", 471.1909, tol = 1.0)
  expect_manual_num_approx(res, "IC_LML2", -237.0858, tol = 1.0)
  expect_manual_num_approx(res, "IC_LOGBF2", 7.080404, tol = 0.25)
  expect_manual_num_approx(res, "IC_DIC3", 471.3905, tol = 1.0)
  expect_manual_num_approx(res, "IC_LML3", -244.1662, tol = 1.0)
  expect_manual_num_approx(res, "IC_LOGBF2", manual_num(res, "IC_LML2") - manual_num(res, "IC_LML3"), tol = 1e-3)
  expect_equal(manual_tag(res, "IC_LOGBF3"), ".")
  expect_equal(manual_num(res, "IC_BF2"), 1)
  expect_equal(manual_num(res, "IC2_ROWS"), 3)
  expect_equal(manual_num(res, "IC2_COLS"), 3)
  expect_manual_num_approx(res, "IC_BFVAL1", 0, tol = 1e-10)
  expect_manual_num_approx(res, "IC_BFVAL2", exp(manual_num(res, "IC_LOGBF2")), tol = 0.05)
  expect_manual_num_approx(res, "IC_BFVAL2", exp(7.080404), tol = 350)
  expect_equal(manual_tag(res, "IC_BFVAL3"), ".")
})
