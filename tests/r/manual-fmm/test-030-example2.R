# Stata 19 Finite Mixture Models Reference Manual — Example 2
# https://www.stata.com/manuals/fmmexample2.pdf
#
# Two-component mixture of Poisson regressions on gsem_mixture.dta (N = 3,677):
#   describe / notes
#   fmm 2, startvalues(randomid, draws(5) seed(15)):
#     poisson drvisits private medicaid c.age##c.age educ actlim chronic
#   estat lcmean
#   estat lcprob
#   predict mu*
#   twoway histogram mu1, width(1) color(stblue) fcolor(%50) lcolor(%50) ||
#          histogram mu2, width(1) color(stred) fcolor(%50) lcolor(%50)
#          legend(off) title("Predicted doctor visits for two groups")

test_that("FMM manual 030 example 2: gsem_mixture 2-class Poisson mixture", {
  res <- run_manual_example(
    c(
      'use "gsem_mixture.dta", clear',
      "describe",
      "notes",
      'display "FIT_BEGIN"',
      "fmm 2, startvalues(randomid, draws(5) seed(15)): poisson drvisits private medicaid c.age##c.age educ actlim chronic",
      'display "FIT_END"',
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"',
      'display "LCP_BEGIN"',
      "estat lcprob",
      'display "LCP_END"',
      "predict mu*",
      'twoway histogram mu1, width(1) color(stblue) fcolor(%50) lcolor(%50) || histogram mu2, width(1) color(stred) fcolor(%50) lcolor(%50) legend(off) title("Predicted doctor visits for two groups")',
      'graph export "ex2_mu.svg", replace'
    ),
    data = "gsem_mixture"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  fit <- manual_section(res, "FIT_BEGIN", "FIT_END")
  expect_manual_output_match(fit, "Finite mixture model\\s+Number of obs\\s*=\\s*3,677")
  expect_manual_row_approx(fit, "^\\s*Log likelihood\\s*=", -11502.686, tol = 1e-2)
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(0.877227, 0.0494614, 17.74, 0.000, 0.7802845, 0.9741696), tol = 1e-2, label = "2.Class _cons")

  # Class 1 Poisson (frequent users)
  expect_manual_row_approx(fit, "^\\s*private\\s+", c(0.138229, 0.0247626, 5.58, 0.000, 0.0896951, 0.1867629), tol = 2e-3, label = "c1 private")
  expect_manual_row_approx(fit, "^\\s*chronic\\s+", c(0.1970511, 0.0088783, 22.19, 0.000, 0.17965, 0.2144523), tol = 2e-3, label = "c1 chronic")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(-8.051256, 1.741677, -4.62, 0.000, -11.46488, -4.637632), tol = 2e-2, label = "c1 _cons")

  # Class 2 Poisson (infrequent users)
  expect_manual_row_approx(fit, "^\\s*private\\s+", c(0.2077415, 0.0306353, 6.78, 0.000, 0.1476974, 0.2677856), tol = 2e-3, label = "c2 private")
  expect_manual_row_approx(fit, "^\\s*chronic\\s+", c(0.3191166, 0.0089757, 35.55, 0.000, 0.3015247, 0.3367086), tol = 2e-3, label = "c2 chronic")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(-14.25713, 2.101964, -6.78, 0.000, -18.37691, -10.13736), tol = 2e-2, label = "c2 _cons")

  lcm <- manual_section(res, "LCM_BEGIN", "LCM_END")
  expect_manual_output_match(lcm, "Latent class marginal means\\s+Number of obs\\s*=\\s*3,677")
  expect_manual_row_approx(lcm, "^\\s*drvisits\\s+", c(13.95943, 0.1767506, 78.98, 0.000, 13.613, 14.30585), tol = 1e-2, label = "lcmean 1")
  expect_manual_row_approx(lcm, "^\\s*drvisits\\s+", c(3.801692, 0.0587685, 64.69, 0.000, 3.686508, 3.916876), tol = 1e-2, label = "lcmean 2")

  lcp <- manual_section(res, "LCP_BEGIN", "LCP_END")
  expect_manual_row_approx(lcp, "^\\s*1\\s+", c(0.2937527, 0.0102614, 0.2740502, 0.3142586), tol = 2e-3, label = "lcprob 1")
  expect_manual_row_approx(lcp, "^\\s*2\\s+", c(0.7062473, 0.0102614, 0.6857414, 0.7259498), tol = 2e-3, label = "lcprob 2")

  expect_manual_plot_saved(res, "ex2_mu.svg")
})
