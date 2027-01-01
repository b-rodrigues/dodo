# Stata 19 Multilevel Mixed-Effects Reference Manual — mepoisson
# https://www.stata.com/manuals/memepoisson.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept model (epilepsy.dta)
# - Example 2: Two-level random-slope model (epilepsy.dta)
# - Example 3: Three- and four-level random-intercept model (melanoma.dta)

test_that("ME manual 024 mepoisson: Examples 1 and 2 epilepsy.dta match manual", {
  res <- run_manual_example(
    c(
      'use "epilepsy.dta", clear',
      'display "EX1_BEGIN"',
      'mepoisson seizures treat lbas lbas_trt lage v4 || subject:',
      'display "EX2_BEGIN"',
      'mepoisson seizures treat lbas lbas_trt lage visit || subject: visit, covariance(unstructured) intpoints(9) nolog'
    ),
    data = "epilepsy"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Mixed-effects Poisson regression\\s+Number of obs\\s*=\\s*236")
  expect_manual_row_approx(ex1, "Number of groups\\s*=", 59, tol = 0, label = "ex1 groups")
  expect_manual_row_approx(ex1, "Wald chi2\\(5\\)\\s*=", 121.70, tol = 0.5, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -665.29067, tol = 1e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*treat\\s+", c(-0.9330306, 0.4007512, -2.33, 0.020), tol = 2e-3, label = "ex1 treat")
  expect_manual_row_approx(ex1, "^\\s*lbas\\s+", c(0.8844225, 0.1312033, 6.74, 0.000), tol = 2e-3, label = "ex1 lbas")
  expect_manual_row_approx(ex1, "^\\s*lbas_trt\\s+", c(0.3382561, 0.2033021, 1.66, 0.096), tol = 2e-3, label = "ex1 lbas_trt")
  expect_manual_row_approx(ex1, "^\\s*lage\\s+", c(0.4842226, 0.3471905, 1.39, 0.163), tol = 2e-3, label = "ex1 lage")
  expect_manual_row_approx(ex1, "^\\s*v4\\s+", c(-0.1610871, 0.0545758, -2.95, 0.003), tol = 1e-3, label = "ex1 v4")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s+", c(2.154578, 0.2199928, 9.79, 0.000), tol = 2e-3, label = "ex1 _cons")
  expect_manual_row_approx(ex1, "var\\(_cons\\)", c(0.2528664, 0.0589844), tol = 2e-3, label = "ex1 var")
  expect_manual_row_approx(ex1, "chibar2\\(01\\)\\s*=", 304.74, tol = 0.5, label = "ex1 chibar2")

  ex2 <- manual_section(res, "EX2_BEGIN")
  expect_manual_row_approx(ex2, "Integration pts\\.\\s*=", 9, tol = 0, label = "ex2 pts")
  expect_manual_row_approx(ex2, "Wald chi2\\(5\\)\\s*=", 115.56, tol = 0.5, label = "ex2 Wald")
  expect_manual_row_approx(ex2, "Log likelihood\\s*=", -655.68103, tol = 1e-2, label = "ex2 ll")
  expect_manual_row_approx(ex2, "^\\s*treat\\s+", c(-0.9286592, 0.4021715, -2.31, 0.021), tol = 2e-3, label = "ex2 treat")
  expect_manual_row_approx(ex2, "^\\s*visit\\s+", c(-0.2664098, 0.1647098, -1.62, 0.106), tol = 2e-3, label = "ex2 visit")
  expect_manual_row_approx(ex2, "^\\s*_cons\\s+", c(2.099555, 0.2203749, 9.53, 0.000), tol = 2e-3, label = "ex2 _cons")
  expect_manual_row_approx(ex2, "var\\(visit\\)", c(0.5314803, 0.229385), tol = 5e-3, label = "ex2 var visit")
  expect_manual_row_approx(ex2, "var\\(_cons\\)", c(0.2514923, 0.0587902), tol = 2e-3, label = "ex2 var _cons")
  expect_manual_row_approx(ex2, "cov\\(visit", c(0.0028715, 0.0887037), tol = 3e-3, label = "ex2 cov")
  expect_manual_row_approx(ex2, "chi2\\(3\\)\\s*=", 324.54, tol = 0.5, label = "ex2 LR chi2")
})

test_that("ME manual 024 mepoisson: Example 3 melanoma.dta 3- and 4-level match manual", {
  res <- run_manual_example(
    c(
      'use "melanoma.dta", clear',
      'display "L3_BEGIN"',
      'mepoisson deaths uv, exposure(expected) || nation: || region:',
      'display "L4_BEGIN"',
      'mepoisson deaths uv, exposure(expected) || nation: || region: || county:, intmethod(mcaghermite)'
    ),
    data = "melanoma"
  )

  expect_identical(res$status, 0L, info = res$output)

  l3 <- manual_section(res, "L3_BEGIN", "L4_BEGIN")
  expect_manual_output_match(l3, "Mixed-effects Poisson regression\\s+Number of obs\\s*=\\s*354")
  expect_manual_row_approx(l3, "Wald chi2\\(1\\)\\s*=", 6.12, tol = 0.1, label = "l3 Wald")
  expect_manual_row_approx(l3, "Log likelihood\\s*=", -1095.31, tol = 0.05, label = "l3 ll")
  expect_manual_row_approx(l3, "^\\s*uv\\s+", c(-0.0282041, 0.0113998, -2.47, 0.013), tol = 2e-3, label = "l3 uv")
  expect_manual_row_approx(l3, "^\\s*_cons\\s+", c(-0.0639672, 0.1335515, -0.48, 0.632), tol = 3e-3, label = "l3 _cons")
  expect_manual_row_approx(l3, "var\\(_cons\\)", c(0.1371732, 0.0723303), tol = 3e-3, occurrence = 1L, label = "l3 nation var")
  expect_manual_row_approx(l3, "var\\(_cons\\)", c(0.0483483, 0.0109079), tol = 2e-3, occurrence = 2L, label = "l3 region var")
  expect_manual_row_approx(l3, "chi2\\(2\\)\\s*=", 1256.93, tol = 1.0, label = "l3 LR chi2")

  l4 <- manual_section(res, "L4_BEGIN")
  expect_manual_output_match(l4, "Integration method:\\s+mcaghermite")
  expect_manual_row_approx(l4, "Wald chi2\\(1\\)\\s*=", 8.62, tol = 0.1, label = "l4 Wald")
  expect_manual_row_approx(l4, "Log likelihood\\s*=", -1086.6754, tol = 0.05, label = "l4 ll")
  expect_manual_row_approx(l4, "^\\s*uv\\s+", c(-0.0334702, 0.0113968, -2.94, 0.003), tol = 2e-3, label = "l4 uv")
  expect_manual_row_approx(l4, "^\\s*_cons\\s+", c(-0.0864583, 0.1299275, -0.67, 0.506), tol = 3e-3, label = "l4 _cons")
  expect_manual_row_approx(l4, "var\\(_cons\\)", c(0.1288627, 0.0681643), tol = 3e-3, occurrence = 1L, label = "l4 nation var")
  expect_manual_row_approx(l4, "var\\(_cons\\)", c(0.0406279, 0.0105154), tol = 2e-3, occurrence = 2L, label = "l4 region var")
  expect_manual_row_approx(l4, "var\\(_cons\\)", c(0.0146672, 0.0050979), tol = 2e-3, occurrence = 3L, label = "l4 county var")
  expect_manual_row_approx(l4, "chi2\\(3\\)\\s*=", 1274.19, tol = 1.0, label = "l4 LR chi2")
})
