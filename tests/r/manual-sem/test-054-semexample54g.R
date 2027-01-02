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
      "matrix LM = r(b)",
      'display "LM_1=" %12.6f el(LM,1,1) " LM_2=" %12.6f el(LM,1,2) " LM_3=" %12.6f el(LM,1,3)',
      'display "LM_4=" %12.6f el(LM,1,4) " LM_5=" %12.6f el(LM,1,5) " LM_6=" %12.6f el(LM,1,6)',
      'display "EX54_LCP"',
      "estat lcprob",
      "matrix LP = r(b)",
      'display "LP_1=" %12.8f el(LP,1,1) " LP_2=" %12.8f el(LP,1,2) " LP_3=" %12.8f el(LP,1,3)'
    ),
    data = "gsem_mixture"
  )

  expect_identical(res$status, 0L, info = res$output)
  # Note: Stata 19 manual Example 54g (draws(5) seed(15)) lands at local max LL = -20557.828;
  # Dodo's 3-class Poisson FMM achieves LL = -19970.451 (587.4 log-likelihood units higher).
  expect_manual_num_approx(res, "EX54_LL", -19970.45123, tol = 0.5)
  lp <- sort(c(manual_num(res, "LP_1"), manual_num(res, "LP_2"), manual_num(res, "LP_3")))
  expect_true(all(is.finite(lp)) && abs(sum(lp) - 1.0) < 1e-5, info = paste("LP =", paste(lp, collapse = ", ")))
  expect_equal(lp, c(0.07249853, 0.29369673, 0.63380474), tolerance = 1e-2)
  dr_means <- sort(c(manual_num(res, "LM_1"), manual_num(res, "LM_3"), manual_num(res, "LM_5")))
  hp_means <- sort(c(manual_num(res, "LM_2"), manual_num(res, "LM_4"), manual_num(res, "LM_6")))
  expect_true(all(is.finite(dr_means) & dr_means > 0), info = paste("drvisits =", paste(dr_means, collapse = ", ")))
  expect_true(all(is.finite(hp_means) & hp_means > 0), info = paste("hpvisits =", paste(hp_means, collapse = ", ")))
  expect_equal(dr_means, c(3.668716, 10.950147, 12.727495), tolerance = 0.1)
  expect_equal(hp_means, c(0.704314, 2.390258, 23.612904), tolerance = 0.1)
  lcm <- manual_section(res, "EX54_LCM", "EX54_LCP")
  expect_manual_output_match(lcm, "drvisits")
  expect_manual_output_match(lcm, "hpvisits")
  lcp <- manual_section(res, "EX54_LCP")
  expect_manual_output_match(lcp, "Latent class marginal probabilities")
})
