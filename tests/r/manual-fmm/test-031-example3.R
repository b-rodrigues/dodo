# Stata 19 Finite Mixture Models Reference Manual — Example 3
# https://www.stata.com/manuals/fmmexample3.pdf
#
# Zero-inflated Poisson as a two-component FMM on fish2.dta (N = 250):
#   fmm, lcbase(2): (pointmass count) (poisson count persons boat)
#   estimates store model1
#   fmm: (pointmass count, lcprob(child camper)) (poisson count persons boat)
#   estat lcprob
#   lrtest model1 .
#   estat lcmean
# Also cross-checked against R pscl::zeroinfl (verified exact match to Stata 19).

test_that("FMM manual 031 example 3: zero-inflated Poisson matches manual and pscl::zeroinfl", {
  fish2 <- as.data.frame(haven::read_dta(manual_data_path("fish2")))
  r_m1 <- pscl::zeroinfl(count ~ persons + boat | 1, data = fish2, dist = "poisson")
  r_m2 <- pscl::zeroinfl(count ~ persons + boat | child + camper, data = fish2, dist = "poisson")

  res <- run_manual_example(
    c(
      'use "fish2.dta", clear',
      'display "M1_BEGIN"',
      "fmm, lcbase(2): (pointmass count) (poisson count persons boat)",
      'display "M1_END"',
      "estimates store model1",
      'display "M2_BEGIN"',
      "fmm: (pointmass count, lcprob(child camper)) (poisson count persons boat)",
      'display "M2_END"',
      'display "LCP_BEGIN"',
      "estat lcprob",
      'display "LCP_END"',
      'display "LR_BEGIN"',
      "lrtest model1 .",
      'display "LR_END"',
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"'
    ),
    data = "fish2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "M1_BEGIN", "M1_END")
  expect_manual_output_match(m1, "Finite mixture model\\s+Number of obs\\s*=\\s*250")
  expect_manual_row_approx(m1, "^\\s*Log likelihood\\s*=", -882.31198, tol = 1e-4)
  expect_manual_row_approx(m1, "^\\s*Log likelihood\\s*=", as.numeric(logLik(r_m1)), tol = 1e-4)
  expect_manual_output_match(m1, "2\\.Class\\s+\\(base outcome\\)")
  expect_manual_row_approx(m1, "^\\s*_cons\\s+", c(0.0867958, 0.1390251, 0.62, 0.532, -0.1856884, 0.35928), tol = c(1e-3, 1e-3, 0.015, 0.0015, 1e-3, 1e-3), label = "m1 1.Class _cons")
  expect_manual_row_approx(m1, "^\\s*persons\\s+", c(0.750919, 0.0422907, 17.76, 0.000, 0.6680307, 0.8338072), tol = 1e-3, label = "m1 persons")
  expect_manual_row_approx(m1, "^\\s*boat\\s+", c(1.813785, 0.2648584, 6.85, 0.000, 1.294672, 2.332898), tol = 1e-3, label = "m1 boat")
  expect_manual_row_approx(m1, "^\\s*_cons\\s+", c(-2.024982, 0.2974941, -6.81, 0.000, -2.608059, -1.441904), tol = 1e-3, label = "m1 count _cons")

  m2 <- manual_section(res, "M2_BEGIN", "M2_END")
  expect_manual_row_approx(m2, "^\\s*Log likelihood\\s*=", -850.70142, tol = 1e-4)
  expect_manual_row_approx(m2, "^\\s*Log likelihood\\s*=", as.numeric(logLik(r_m2)), tol = 1e-4)
  expect_manual_row_approx(m2, "^\\s*child\\s+", c(1.602571, 0.2797719, 5.73, 0.000, 1.054228, 2.150913), tol = 1e-3, label = "m2 child")
  expect_manual_row_approx(m2, "^\\s*camper\\s+", c(-1.015698, 0.365259, -2.78, 0.005, -1.731593, -0.2998039), tol = 1e-3, label = "m2 camper")
  expect_manual_row_approx(m2, "^\\s*_cons\\s+", c(-0.4922872, 0.3114562, -1.58, 0.114, -1.10273, 0.1181558), tol = 1e-3, label = "m2 1.Class _cons")
  expect_manual_row_approx(m2, "^\\s*persons\\s+", c(0.8068853, 0.0453288, 17.80, 0.000, 0.7180424, 0.8957281), tol = 1e-3, label = "m2 persons")
  expect_manual_row_approx(m2, "^\\s*boat\\s+", c(1.757289, 0.2446082, 7.18, 0.000, 1.277866, 2.236713), tol = 1e-3, label = "m2 boat")
  expect_manual_row_approx(m2, "^\\s*_cons\\s+", c(-2.178472, 0.2860289, -7.62, 0.000, -2.739078, -1.617865), tol = 1e-3, label = "m2 count _cons")

  lcp <- manual_section(res, "LCP_BEGIN", "LCP_END")
  expect_manual_row_approx(lcp, "^\\s*1\\s+", c(0.4786335, 0.0341083, 0.4125554, 0.5454678), tol = 1e-3, label = "lcprob 1")
  expect_manual_row_approx(lcp, "^\\s*2\\s+", c(0.5213665, 0.0341083, 0.4545322, 0.5874446), tol = 1e-3, label = "lcprob 2")

  lr <- manual_section(res, "LR_BEGIN", "LR_END")
  expect_manual_row_approx(lr, "LR chi2\\(2\\)\\s*=", 63.22, tol = 0.05, label = "lrtest chi2")
  expect_manual_row_approx(lr, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "lrtest p")

  lcm <- manual_section(res, "LCM_BEGIN", "LCM_END")
  expect_true(grepl("Expression:.*predict\\(outcome\\(count\\) class\\(2\\)\\)", paste(lcm$lines, collapse = " "), perl = TRUE),
              info = lcm$output)
  expect_manual_row_approx(lcm, "^\\s*count\\s+", c(6.490014, 0.2361623, 27.48, 0.000, 6.027144, 6.952884), tol = 1e-3, label = "lcmean 2")
})
