# Stata 19 Multilevel Mixed-Effects Reference Manual — meoprobit
# https://www.stata.com/manuals/memeoprobit.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept model (tvsfpors.dta)
# - Example 2: Three-level random-intercept model + lrtest (tvsfpors.dta)

test_that("ME manual 022 meoprobit: Examples 1 and 2 tvsfpors.dta match manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'display "EX1_BEGIN"',
      'meoprobit thk prethk cc##tv || school:',
      'estimates store r_2',
      'display "EX2_BEGIN"',
      'meoprobit thk prethk cc##tv || school: || class:',
      'display "LR_BEGIN"',
      'lrtest r_2 .'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Mixed-effects oprobit regression\\s+Number of obs\\s*=\\s*1,600")
  expect_manual_row_approx(ex1, "Number of groups\\s*=", 28, tol = 0, label = "ex1 groups")
  expect_manual_row_approx(ex1, "Wald chi2\\(4\\)\\s*=", 128.05, tol = 0.5, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -2121.7715, tol = 1e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*prethk\\s+", c(0.2369804, 0.0227739, 10.41, 0.000), tol = 2e-3, label = "ex1 prethk")
  expect_manual_row_approx(ex1, "^\\s*1\\.cc\\s+", c(0.5490957, 0.1255108, 4.37, 0.000), tol = 2e-3, label = "ex1 1.cc")
  expect_manual_row_approx(ex1, "^\\s*1\\.tv\\s+", c(0.1695405, 0.1215889, 1.39, 0.163), tol = 2e-3, label = "ex1 1.tv")
  expect_manual_row_approx(ex1, "^\\s*1 1\\s+", c(-0.2951837, 0.1751969, -1.68, 0.092), tol = 2e-3, label = "ex1 cc#tv")
  expect_manual_row_approx(ex1, "/cut1\\s+", c(-0.0682011, 0.1003374), tol = 2e-3, label = "ex1 cut1")
  expect_manual_row_approx(ex1, "/cut2\\s+", c(0.67681, 0.1008836), tol = 2e-3, label = "ex1 cut2")
  expect_manual_row_approx(ex1, "/cut3\\s+", c(1.390649, 0.1037494), tol = 2e-3, label = "ex1 cut3")
  expect_manual_row_approx(ex1, "var\\(_cons\\)", c(0.0288527, 0.0146201), tol = 1e-3, label = "ex1 var")
  expect_manual_row_approx(ex1, "chibar2\\(01\\)\\s*=", 11.98, tol = 0.05, label = "ex1 chibar2")

  ex2 <- manual_section(res, "EX2_BEGIN", "LR_BEGIN")
  expect_manual_output_match(ex2, "Mixed-effects oprobit regression\\s+Number of obs\\s*=\\s*1,600")
  expect_manual_row_approx(ex2, "^\\s*school\\s+", c(28, 18, 57.1, 137), tol = 0.1, label = "ex2 school")
  expect_manual_row_approx(ex2, "^\\s*class\\s+", c(135, 1, 11.9, 28), tol = 0.1, label = "ex2 class")
  expect_manual_row_approx(ex2, "Wald chi2\\(4\\)\\s*=", 124.20, tol = 0.5, label = "ex2 Wald")
  expect_manual_row_approx(ex2, "Log likelihood\\s*=", -2116.6981, tol = 1e-2, label = "ex2 ll")
  expect_manual_row_approx(ex2, "^\\s*prethk\\s+", c(0.238841, 0.0231446, 10.32, 0.000), tol = 2e-3, label = "ex2 prethk")
  expect_manual_row_approx(ex2, "^\\s*1\\.cc\\s+", c(0.5254813, 0.1285816, 4.09, 0.000), tol = 2e-3, label = "ex2 1.cc")
  expect_manual_row_approx(ex2, "^\\s*1\\.tv\\s+", c(0.1455573, 0.1255827, 1.16, 0.246), tol = 2e-3, label = "ex2 1.tv")
  expect_manual_row_approx(ex2, "^\\s*1 1\\s+", c(-0.2426203, 0.1811999, -1.34, 0.181), tol = 2e-3, label = "ex2 cc#tv")
  expect_manual_row_approx(ex2, "/cut1\\s+", c(-0.074617, 0.1029791), tol = 2e-3, label = "ex2 cut1")
  expect_manual_row_approx(ex2, "/cut2\\s+", c(0.6863046, 0.1034813), tol = 2e-3, label = "ex2 cut2")
  expect_manual_row_approx(ex2, "/cut3\\s+", c(1.413686, 0.1064889), tol = 2e-3, label = "ex2 cut3")
  expect_manual_row_approx(ex2, "var\\(_cons\\)", c(0.0186456, 0.0160226), tol = 1e-3, occurrence = 1L, label = "ex2 school var")
  expect_manual_row_approx(ex2, "var\\(_cons\\)", c(0.0519974, 0.0224014), tol = 1e-3, occurrence = 2L, label = "ex2 class var")
  expect_manual_row_approx(ex2, "chi2\\(2\\)\\s*=", 22.13, tol = 0.1, label = "ex2 LR chi2")

  lr <- manual_section(res, "LR_BEGIN")
  expect_manual_row_approx(lr, "LR chi2\\(1\\)\\s*=", 10.15, tol = 0.05, label = "lrtest chi2")
  expect_manual_row_approx(lr, "Prob > chi2\\s*=", 0.0014, tol = 5e-4, label = "lrtest p")
})
