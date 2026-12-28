# Stata 19 Bayesian Analysis Reference Manual — bayestest model
# https://www.stata.com/manuals/bayesbayestestmodel.pdf
#
# Example 1: Computing posterior probabilities of models
#   use auto, clear
#   generate weight1 = weight/100
#   generate length1 = length/10
#   set seed 14
#   bayesmh mpg, likelihood(normal({var}))
#       prior({mpg:}, flat) prior({var}, jeffreys)
#       saving(meanonly_simdata) burnin(3500)
#   estimates store meanonly
#   set seed 14
#   bayesmh mpg length1, likelihood(normal({var}))
#       prior({mpg:}, flat) prior({var}, jeffreys)
#       saving(length_simdata) burnin(3500)
#   estimates store length
#   set seed 14
#   bayesmh mpg weight1, likelihood(normal({var}))
#       prior({mpg:}, flat) prior({var}, jeffreys)
#       saving(weight_simdata) burnin(3500)
#   estimates store weight
#   set seed 14
#   bayesmh mpg weight1 length1, likelihood(normal({var}))
#       prior({mpg:}, flat) prior({var}, jeffreys)
#       saving(full_simdata) burnin(3500)
#   estimates store full
#   bayestest model meanonly length weight full
# Example 2: specify prior probabilities of models with prior().
#   bayestest model meanonly length weight full, prior(0.1 0.1 0.6 0.2)
# Example 1 reports log(ML) -234.6462/-198.7678/-198.2075/-196.8619,
# P(M) 0.2500 each, P(M|y) 0.0000/0.1055/0.1848/0.7097. Example 2 reports
# P(M) 0.1/0.1/0.6/0.2 and P(M|y) 0.0000/0.0401/0.4210/0.5389.

test_that("Bayesian manual 063 bayestestmodel: model posterior probabilities and stored results match manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate weight1 = weight/100",
      "generate length1 = length/10",
      "set seed 14",
      "bayesmh mpg, likelihood(normal({var})) ///",
      "  prior({mpg:}, flat) prior({var}, jeffreys) ///",
      "  saving(meanonly_simdata) burnin(3500)",
      "estimates store meanonly",
      "set seed 14",
      "bayesmh mpg length1, likelihood(normal({var})) ///",
      "  prior({mpg:}, flat) prior({var}, jeffreys) ///",
      "  saving(length_simdata) burnin(3500)",
      "estimates store length",
      "set seed 14",
      "bayesmh mpg weight1, likelihood(normal({var})) ///",
      "  prior({mpg:}, flat) prior({var}, jeffreys) ///",
      "  saving(weight_simdata) burnin(3500)",
      "estimates store weight",
      "set seed 14",
      "bayesmh mpg weight1 length1, likelihood(normal({var})) ///",
      "  prior({mpg:}, flat) prior({var}, jeffreys) ///",
      "  saving(full_simdata) burnin(3500)",
      "estimates store full",
      "bayestest model meanonly length weight full",
      'display "TM_NAMES=" r(names)',
      'display "TM_METHOD=" r(marglmethod)',
      'display "TM_ROWS=" rowsof(r(test))',
      'display "TM_COLS=" colsof(r(test))',
      'display "TM1_ML1=" r(test)[1,1]',
      'display "TM1_ML2=" r(test)[2,1]',
      'display "TM1_ML3=" r(test)[3,1]',
      'display "TM1_ML4=" r(test)[4,1]',
      'display "TM1_P1=" r(test)[1,2]',
      'display "TM1_P2=" r(test)[2,2]',
      'display "TM1_P3=" r(test)[3,2]',
      'display "TM1_P4=" r(test)[4,2]',
      'display "TM1_POST1=" r(test)[1,3]',
      'display "TM1_POST2=" r(test)[2,3]',
      'display "TM1_POST3=" r(test)[3,3]',
      'display "TM1_POST4=" r(test)[4,3]',
      "bayestest model meanonly length weight full, prior(0.1 0.1 0.6 0.2)",
      'display "TM2_ROWS=" rowsof(r(test))',
      'display "TM2_COLS=" colsof(r(test))',
      'display "TM_PM1=" r(test)[1,2]',
      'display "TM_PM2=" r(test)[2,2]',
      'display "TM_PM3=" r(test)[3,2]',
      'display "TM_PM4=" r(test)[4,2]',
      'display "TM_POST1=" r(test)[1,3]',
      'display "TM_POST2=" r(test)[2,3]',
      'display "TM_POST3=" r(test)[3,3]',
      'display "TM_POST4=" r(test)[4,3]'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74, iterations = "13,500", burnin = "3,500")
  expect_manual_output_match(res, "Bayesian model tests")
  expect_manual_output_match(res, "log\\(ML\\)\\s+P\\(M\\)\\s+P\\(M\\|y\\)")
  expect_manual_output_match(res, "^\\s*meanonly\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_manual_output_match(res, "^\\s*length\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_manual_output_match(res, "^\\s*weight\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_manual_output_match(res, "^\\s*full\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_manual_output_match(res, "Marginal likelihood \\(ML\\) is computed")
  expect_manual_output_match(res, "Laplace(?:--|–|-\\s*)Metropolis approximation")
  expect_true(grepl("meanonly", manual_tag(res, "TM_NAMES")))
  expect_true(grepl("length", manual_tag(res, "TM_NAMES")))
  expect_true(grepl("weight", manual_tag(res, "TM_NAMES")))
  expect_true(grepl("full", manual_tag(res, "TM_NAMES")))
  expect_equal(manual_tag(res, "TM_METHOD"), "lmetropolis")
  expect_equal(manual_num(res, "TM_ROWS"), 4)
  expect_equal(manual_num(res, "TM_COLS"), 3)
  expect_manual_num_approx(res, "TM1_ML1", -234.6462, tol = 0.05 * abs(-234.6462))
  expect_manual_num_approx(res, "TM1_ML2", -198.7678, tol = 0.05 * abs(-198.7678))
  expect_manual_num_approx(res, "TM1_ML3", -198.2075, tol = 0.05 * abs(-198.2075))
  expect_manual_num_approx(res, "TM1_ML4", -196.8619, tol = 0.05 * abs(-196.8619))
  expect_manual_num_approx(res, "TM1_P1", 0.25, tol = 1e-6)
  expect_manual_num_approx(res, "TM1_P2", 0.25, tol = 1e-6)
  expect_manual_num_approx(res, "TM1_P3", 0.25, tol = 1e-6)
  expect_manual_num_approx(res, "TM1_P4", 0.25, tol = 1e-6)
  expect_manual_num_approx(res, "TM1_POST1", 0.0000, tol = 0.05)
  expect_manual_num_approx(res, "TM1_POST2", 0.1055, tol = 0.05)
  expect_manual_num_approx(res, "TM1_POST3", 0.1848, tol = 0.05)
  expect_manual_num_approx(res, "TM1_POST4", 0.7097, tol = 0.05)
  expect_equal(manual_num(res, "TM2_ROWS"), 4)
  expect_equal(manual_num(res, "TM2_COLS"), 3)
  expect_manual_num_approx(res, "TM_PM1", 0.1, tol = 1e-6)
  expect_manual_num_approx(res, "TM_PM2", 0.1, tol = 1e-6)
  expect_manual_num_approx(res, "TM_PM3", 0.6, tol = 1e-6)
  expect_manual_num_approx(res, "TM_PM4", 0.2, tol = 1e-6)
  expect_manual_num_approx(res, "TM_POST1", 0.0000, tol = 0.05)
  expect_manual_num_approx(res, "TM_POST2", 0.0401, tol = 0.05)
  expect_manual_num_approx(res, "TM_POST3", 0.4210, tol = 0.05)
  expect_manual_num_approx(res, "TM_POST4", 0.5389, tol = 0.05)
})
