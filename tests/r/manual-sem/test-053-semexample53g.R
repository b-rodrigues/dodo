# Stata 19 Structural Equation Modeling Reference Manual — Example 53g
# https://www.stata.com/manuals/semexample53g.pdf
#
# Finite mixture Poisson regression via gsem (gsem_mixture.dta)

test_that("SEM Example 53g: finite mixture Poisson regression via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_mixture.dta", clear',
      "gsem (drvisits <- private medicaid c.age##c.age educ actlim chronic), poisson",
      'display "EX53_M1"',
      "gsem (drvisits <- private medicaid c.age##c.age educ actlim chronic), poisson lclass(C 2) startvalues(randomid, draws(5) seed(15))",
      'display "M1_LL=" %16.8f e(ll)',
      'display "EX53_LCP1"',
      "estat lcprob",
      'display "EX53_LCM1"',
      "estat lcmean",
      "predict postpr_dr*, classposteriorpr",
      "generate pclass_dr = 1 + (postpr_dr2>0.5)",
      "tabulate pclass_dr",
      'display "EX53_M2"',
      "gsem (hpvisits <- private medicaid c.age##c.age educ actlim chronic), poisson lclass(C 2) startvalues(classid pclass_dr)",
      'display "M2_LL=" %16.8f e(ll)',
      "estat lcprob",
      "predict postpr_hp*, classposteriorpr",
      "generate pclass_hp = 1 + (postpr_hp2>0.5)",
      "tabulate pclass_hp pclass_dr"
    ),
    data = "gsem_mixture"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "M1_LL", -11502.686, tol = 1.0)
  expect_manual_num_approx(res, "M2_LL", -8510.4898, tol = 1.0)
})
