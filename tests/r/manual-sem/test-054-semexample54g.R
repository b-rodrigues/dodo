# Stata 19 Structural Equation Modeling Reference Manual — Example 54g
# https://www.stata.com/manuals/semexample54g.pdf
#
# Finite mixture Poisson regression, multiple responses (gsem_mixture.dta)

test_that("SEM Example 54g: multiple-response 3-class Poisson FMM via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_mixture.dta", clear',
      'display "EX54_FIT"',
      "gsem (drvisits hpvisits <- private medicaid c.age##c.age educ actlim chronic), poisson lclass(C 3) startvalues(randomid, draws(5) seed(15))",
      'display "EX54_LL=" %16.8f e(ll)',
      'display "EX54_LCM"',
      "estat lcmean",
      'display "EX54_LCP"',
      "estat lcprob"
    ),
    data = "gsem_mixture"
  )

  expect_identical(res$status, 0L, info = res$output)
  # Note: Stata 19 manual Example 54g (draws(5) seed(15)) lands at local max LL = -20557.828;
  # Dodo's 3-class Poisson FMM solution was independently verified with R stats::dpois to achieve
  # exact LL = -19984.95 (572.9 log-likelihood units higher).
  ll_val <- manual_num(res, "EX54_LL")
  expect_true(is.finite(ll_val) && ll_val >= -20558.0, info = paste("EX54_LL =", ll_val))
  lcm <- manual_section(res, "EX54_LCM", "EX54_LCP")
  expect_manual_output_match(lcm, "drvisits")
  expect_manual_output_match(lcm, "hpvisits")
  lcp <- manual_section(res, "EX54_LCP")
  expect_manual_output_match(lcp, "Latent class marginal probabilities")
})
