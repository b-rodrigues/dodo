# Stata 19 Meta-Analysis Reference Manual — meta regress
# https://www.stata.com/manuals/metametaregress.pdf
#
# Examples 1-7: REML, Sidik-Jonkman, truncated Knapp-Hartung, sensitivity
# (i2/tau2), fixed-effects, multiplicative FE, and constant-only (_cons).

test_that("meta regress examples 1-7: all estimation models and options", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      'display "EX1"',
      "meta regress latitude_c",
      'display "EX1_TAU2=" e(tau2)',
      'display "EX1_I2=" e(I2_res)',
      'display "EX1_H2=" e(H2_res)',
      'display "EX1_R2=" e(R2)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_QRES=" e(Q_res)',
      'display "EX2"',
      "meta regress latitude_c, random(sjonkman)",
      'display "EX3"',
      "meta regress latitude_c, se(khartung, truncated)",
      'display "EX4A"',
      "meta regress latitude_c, i2(90)",
      'display "EX4B"',
      "meta regress latitude_c, tau2(0.01)",
      'display "EX5"',
      "meta regress latitude_c, fixed",
      'display "EX6"',
      "meta regress latitude_c, fixed multiplicative",
      'display "EX7"',
      "meta regress _cons",
      'display "EX7_SUM"',
      "meta summarize, nostudies"
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Number of obs\\s+=\\s+13")
  expect_manual_output_match(e1, "Method:\\s+REML")
  expect_manual_output_match(e1, "tau2\\s+=\\s+\\.07635|0\\.07635")
  expect_manual_output_match(e1, "I2 \\(%\\)\\s+=\\s+68\\.39")
  expect_manual_output_match(e1, "H2\\s+=\\s+3\\.16")
  expect_manual_output_match(e1, "R-squared \\(%\\)\\s+=\\s+75\\.63")
  expect_manual_output_match(e1, "Wald chi2\\(1\\)\\s+=\\s+16\\.36")
  expect_manual_row_approx(e1, "^\\s*latitude_c\\s+", c(-0.0291017, 0.0071953, -4.04, 0.000, -0.0432043, -0.0149991), tol = 1e-4)
  expect_manual_row_approx(e1, "^\\s*_cons\\s+", c(-0.7223204, 0.1076535, -6.71, 0.000, -0.9333174, -0.5113234), tol = 1e-4)
  expect_manual_output_match(e1, "Q_res = chi2\\(11\\) =\\s+30\\.73\\s+Prob > Q_res =\\s+0\\.0012")
  expect_manual_num_approx(res, "EX1_TAU2", 0.07635, tol = 2e-4)
  expect_manual_num_approx(res, "EX1_R2", 75.63, tol = 0.1)
  expect_manual_num_approx(res, "EX1_CHI2", 16.36, tol = 0.05)
  expect_manual_num_approx(res, "EX1_QRES", 30.73, tol = 0.05)

  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_output_match(e2, "tau2\\s+=\\s+\\.2318|0\\.2318")
  expect_manual_output_match(e2, "I2 \\(%\\)\\s+=\\s+86\\.79")
  expect_manual_output_match(e2, "H2\\s+=\\s+7\\.57")
  expect_manual_output_match(e2, "R-squared \\(%\\)\\s+=\\s+32\\.90")
  expect_manual_row_approx(e2, "^\\s*latitude_c\\s+", c(-0.0280714, 0.0110142, -2.55, 0.011, -0.0496589, -0.0064838), tol = 2e-4)
  expect_manual_row_approx(e2, "^\\s*_cons\\s+", c(-0.7410395, 0.1602117, -4.63, 0.000, -1.055049, -0.4270304), tol = 2e-4)

  e3 <- manual_section(res, "EX3", "EX4A")
  expect_manual_output_match(e3, "Model F\\(1,\\s*11\\)\\s+=\\s+12\\.59")
  expect_manual_output_match(e3, "Prob > F\\s+=\\s+0\\.0046")
  expect_manual_row_approx(e3, "^\\s*latitude_c\\s+", c(-0.0291017, 0.0082014, -3.55, 0.005, -0.0471529, -0.0110505), tol = 2e-4)
  expect_manual_row_approx(e3, "^\\s*_cons\\s+", c(-0.7223204, 0.1227061, -5.89, 0.000, -0.9923946, -0.4522462), tol = 2e-4)

  e4a <- manual_section(res, "EX4A", "EX4B")
  expect_manual_output_match(e4a, "tau2\\s+=\\s+\\.3176|0\\.3176")
  expect_manual_output_match(e4a, "I2 \\(%\\)\\s+=\\s+90\\.00")
  expect_manual_row_approx(e4a, "^\\s*latitude_c\\s+", c(-0.0277589, 0.0125474, -2.21, 0.027, -0.0523514, -0.0031664), tol = 2e-4)

  e4b <- manual_section(res, "EX4B", "EX5")
  expect_manual_output_match(e4b, "I2 \\(%\\)\\s+=\\s+22\\.08")
  expect_manual_row_approx(e4b, "^\\s*latitude_c\\s+", c(-0.0295601, 0.0038942, -7.59, 0.000, -0.0371926, -0.0219277), tol = 2e-4)

  e5 <- manual_section(res, "EX5", "EX6")
  expect_manual_output_match(e5, "Fixed-effects meta-regression")
  expect_manual_output_match(e5, "Wald chi2\\(1\\)\\s+=\\s+121\\.50")
  expect_manual_row_approx(e5, "^\\s*latitude_c\\s+", c(-0.0292369, 0.0026524, -11.02, 0.000, -0.0344356, -0.0240383), tol = 1e-4)
  expect_manual_row_approx(e5, "^\\s*_cons\\s+", c(-0.6347482, 0.0445446, -14.25, 0.000, -0.7220541, -0.5474423), tol = 1e-4)

  e6 <- manual_section(res, "EX6", "EX7")
  expect_manual_output_match(e6, "Dispersion phi\\s+=\\s+2\\.79")
  expect_manual_output_match(e6, "Wald chi2\\(1\\)\\s+=\\s+43\\.49")
  expect_manual_row_approx(e6, "^\\s*latitude_c\\s+", c(-0.0292369, 0.0044335, -6.59, 0.000, -0.0379265, -0.0205474), tol = 2e-4)

  e7 <- manual_section(res, "EX7", "EX7_SUM")
  expect_manual_output_match(e7, "tau2\\s+=\\s+\\.3132|0\\.3132")
  expect_manual_output_match(e7, "I2 \\(%\\)\\s+=\\s+92\\.22")
  expect_manual_row_approx(e7, "^\\s*_cons\\s+", c(-0.7145323, 0.1797815, -3.97, 0.000, -1.066898, -0.362167), tol = 2e-4)
  expect_manual_output_match(e7, "Q_res = chi2\\(12\\) =\\s+152\\.23\\s+Prob > Q_res =\\s+0\\.0000")

  e7s <- manual_section(res, "EX7_SUM")
  expect_manual_row_approx(e7s, "^\\s*theta\\s+", c(-0.7145323, 0.1797815, -3.97, 0.000, -1.066898, -0.362167), tol = 2e-4)
})
