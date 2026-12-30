# Stata 19 Multilevel Mixed-Effects Reference Manual — meologit
# https://www.stata.com/manuals/memeologit.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept model (tvsfpors.dta)
# - Example 2: Three-level random-intercept model + lrtest (tvsfpors.dta)

test_that("ME manual 020 meologit: Examples 1 and 2 tvsfpors.dta match manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'display "EX1_BEGIN"',
      'meologit thk prethk cc##tv || school:',
      'estimates store r_2',
      'display "EX2_BEGIN"',
      'meologit thk prethk cc##tv || school: || class:',
      'display "LR_BEGIN"',
      'lrtest r_2 .'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_BEGIN")
  expect_manual_output_match(ex1, "Mixed-effects ologit regression\\s+Number of obs\\s*=\\s*1,600")
  expect_manual_row_approx(ex1, "Number of groups\\s*=", 28, tol = 0, label = "ex1 groups")
  expect_manual_row_approx(ex1, "Wald chi2\\(4\\)\\s*=", 128.06, tol = 0.5, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -2119.7428, tol = 1e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*prethk\\s+", c(0.4032892, 0.03886, 10.38, 0.000), tol = 2e-3, label = "ex1 prethk")
  expect_manual_row_approx(ex1, "^\\s*1\\.cc\\s+", c(0.9237904, 0.204074, 4.53, 0.000), tol = 3e-3, label = "ex1 1.cc")
  expect_manual_row_approx(ex1, "^\\s*1\\.tv\\s+", c(0.2749937, 0.1977424, 1.39, 0.164), tol = 3e-3, label = "ex1 1.tv")
  expect_manual_row_approx(ex1, "^\\s*1 1\\s+", c(-0.4659256, 0.2845963, -1.64, 0.102), tol = 3e-3, label = "ex1 cc#tv")
  expect_manual_row_approx(ex1, "/cut1\\s+", c(-0.0884493, 0.1641062), tol = 2e-3, label = "ex1 cut1")
  expect_manual_row_approx(ex1, "/cut2\\s+", c(1.153364, 0.165616), tol = 2e-3, label = "ex1 cut2")
  expect_manual_row_approx(ex1, "/cut3\\s+", c(2.33195, 0.1734199), tol = 2e-3, label = "ex1 cut3")
  expect_manual_row_approx(ex1, "var\\(_cons\\)", c(0.0735112, 0.0383106), tol = 2e-3, label = "ex1 var")
  expect_manual_row_approx(ex1, "chibar2\\(01\\)\\s*=", 10.72, tol = 0.05, label = "ex1 chibar2")

  ex2 <- manual_section(res, "EX2_BEGIN", "LR_BEGIN")
  expect_manual_output_match(ex2, "Mixed-effects ologit regression\\s+Number of obs\\s*=\\s*1,600")
  expect_manual_row_approx(ex2, "^\\s*school\\s+", c(28, 18, 57.1, 137), tol = 0.1, label = "ex2 school")
  expect_manual_row_approx(ex2, "^\\s*class\\s+", c(135, 1, 11.9, 28), tol = 0.1, label = "ex2 class")
  expect_manual_row_approx(ex2, "Wald chi2\\(4\\)\\s*=", 124.39, tol = 0.5, label = "ex2 Wald")
  expect_manual_row_approx(ex2, "Log likelihood\\s*=", -2114.5881, tol = 1e-2, label = "ex2 ll")
  expect_manual_row_approx(ex2, "^\\s*prethk\\s+", c(0.4085273, 0.039616, 10.31, 0.000), tol = 2e-3, label = "ex2 prethk")
  expect_manual_row_approx(ex2, "^\\s*1\\.cc\\s+", c(0.8844369, 0.2099124, 4.21, 0.000), tol = 3e-3, label = "ex2 1.cc")
  expect_manual_row_approx(ex2, "^\\s*1\\.tv\\s+", c(0.236448, 0.2049065, 1.15, 0.249), tol = 3e-3, label = "ex2 1.tv")
  expect_manual_row_approx(ex2, "^\\s*1 1\\s+", c(-0.3717699, 0.2958887, -1.26, 0.209), tol = 3e-3, label = "ex2 cc#tv")
  expect_manual_row_approx(ex2, "/cut1\\s+", c(-0.0959459, 0.1688988), tol = 2e-3, label = "ex2 cut1")
  expect_manual_row_approx(ex2, "/cut2\\s+", c(1.177478, 0.1704946), tol = 2e-3, label = "ex2 cut2")
  expect_manual_row_approx(ex2, "/cut3\\s+", c(2.383672, 0.1786736), tol = 2e-3, label = "ex2 cut3")
  expect_manual_row_approx(ex2, "var\\(_cons\\)", c(0.0448735, 0.0425387), tol = 2e-3, occurrence = 1L, label = "ex2 school var")
  expect_manual_row_approx(ex2, "var\\(_cons\\)", c(0.1482157, 0.0637521), tol = 2e-3, occurrence = 2L, label = "ex2 class var")
  expect_manual_row_approx(ex2, "chi2\\(2\\)\\s*=", 21.03, tol = 0.1, label = "ex2 LR chi2")

  lr <- manual_section(res, "LR_BEGIN")
  expect_manual_row_approx(lr, "LR chi2\\(1\\)\\s*=", 10.31, tol = 0.05, label = "lrtest chi2")
  expect_manual_row_approx(lr, "Prob > chi2\\s*=", 0.0013, tol = 5e-4, label = "lrtest p")
})
