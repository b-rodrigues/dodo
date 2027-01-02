# Stata 19 Multilevel Mixed-Effects Reference Manual — melogit postestimation
# https://www.stata.com/manuals/memelogitpostestimation.pdf
#
# Worked examples:
# - Example 1: Residual ICC (toenail.dta)
# - Example 2: Predicting random effects & reses (bangladesh.dta)
# - Example 3: Obtaining predicted probabilities (bangladesh.dta)
# - Example 4: Conditional ICC (bangladesh.dta)
# - Example 5: ICC for higher-level models (towerlondon.dta)

test_that("ME manual 015 melogit postestimation: Example 1 toenail.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "toenail.dta", clear',
      'display "FIT_BEGIN"',
      'melogit outcome treatment month trt_month || patient:, intpoints(30)',
      'display "ICC_BEGIN"',
      'estat icc'
    ),
    data = "toenail"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "ICC_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects logistic regression\\s+Number of obs\\s*=\\s*1,908")
  expect_manual_row_approx(fit, "Number of groups\\s*=", 294, tol = 0, label = "groups")
  expect_manual_row_approx(fit, "Wald chi2\\(3\\)\\s*=", 150.61, tol = 0.5, label = "Wald")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -625.38557, tol = 0.05, label = "ll")
  expect_manual_row_approx(fit, "^\\s*treatment\\s+", c(-0.1608934, 0.5802058, -0.28, 0.782), tol = 5e-3, label = "treatment")
  expect_manual_row_approx(fit, "^\\s*month\\s+", c(-0.3911056, 0.0443906, -8.81, 0.000), tol = 2e-3, label = "month")
  expect_manual_row_approx(fit, "^\\s*trt_month\\s+", c(-0.1368286, 0.0680213, -2.01, 0.044), tol = 2e-3, label = "trt_month")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(-1.620355, 0.4322382, -3.75, 0.000), tol = 5e-3, label = "_cons")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(16.0841, 3.062625), tol = 0.05, label = "var(_cons)")
  expect_manual_row_approx(fit, "chibar2\\(01\\)\\s*=", 565.24, tol = 0.5, label = "chibar2")

  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_row_approx(icc, "^\\s*patient\\s+", c(0.8301913, 0.0268433, 0.7709672, 0.8765531), tol = 2e-3, label = "icc")
})

test_that("ME manual 015 melogit postestimation: Examples 2 and 3 bangladesh.dta match manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'display "FIT_BEGIN"',
      'melogit c_use ibn.urban age i.children, noconstant nofvlabel || district: ibn.urban, noconstant cov(unstructured)',
      'predict re_rural re_urban, reffects reses(se_rural se_urban)',
      'by district, sort: generate tolist = (_n==1)',
      'display "RE_BEGIN"',
      'list district re_rural se_rural re_urban se_urban if district <= 10 & tolist, sep(0)',
      'predict p',
      'predict p_fixed, conditional(fixedonly)',
      'display "P_BEGIN"',
      'list c_use p p_fixed age children in 1/20'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "RE_BEGIN")
  expect_manual_row_approx(fit, "Wald chi2\\(6\\)\\s*=", 120.24, tol = 0.5, label = "Wald")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -1199.315, tol = 0.05, label = "ll")
  expect_manual_row_approx(fit, "var\\(0\\.urban\\)", c(0.3897485, 0.1292403), tol = 5e-3, label = "var 0.urban")
  expect_manual_row_approx(fit, "var\\(1\\.urban\\)", c(0.2442899, 0.1450625), tol = 5e-3, label = "var 1.urban")
  expect_manual_row_approx(fit, "cov\\(0\\.urban", c(-0.0161411, 0.1057462), tol = 5e-3, label = "cov")

  re <- manual_section(res, "RE_BEGIN", "P_BEGIN")
  expect_manual_row_approx(re, "^\\s*1\\.\\s+", c(1, -0.9432691, 0.3156852, -0.558359, 0.2332665), tol = 5e-3, label = "d1")
  expect_manual_row_approx(re, "^\\s*118\\.\\s+", c(2, -0.0427011, 0.3822029, 0.0017684, 0.493834), tol = 5e-3, label = "d2")
  expect_manual_row_approx(re, "^\\s*140\\.\\s+", c(4, -0.2864846, 0.3990107, 0.5869046, 0.3988538), tol = 5e-3, label = "d4")
  expect_manual_row_approx(re, "^\\s*352\\.\\s+", c(10, -0.5640147, 0.4769353, 0.0233582, 0.4939753), tol = 5e-3, label = "d10")

  p <- manual_section(res, "P_BEGIN")
  expect_manual_row_approx(p, "^\\s*1\\.\\s+No\\s+", c(0.3572114, 0.4927182), tol = 5e-3, label = "p1")
  expect_manual_row_approx(p, "^\\s*2\\.\\s+No\\s+", c(0.21293, 0.3210403), tol = 5e-3, label = "p2")
  expect_manual_row_approx(p, "^\\s*20\\.\\s+No\\s+", c(0.4993888, 0.6355067), tol = 5e-3, label = "p20")
})

test_that("ME manual 015 melogit postestimation: Example 4 bangladesh.dta conditional ICC matches manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'display "FIT_BEGIN"',
      'melogit c_use i.urban age i.children, nofvlabel || district: i.urban, covariance(unstructured)',
      'display "ICC_BEGIN"',
      'estat icc'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "ICC_BEGIN")
  expect_manual_row_approx(fit, "Wald chi2\\(5\\)\\s*=", 97.50, tol = 0.5, label = "Wald")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -1199.315, tol = 0.05, label = "ll")
  expect_manual_row_approx(fit, "var\\(1\\.urban\\)", c(0.6663237, 0.3224689), tol = 5e-3, label = "var 1.urban")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(0.3897448, 0.1292463), tol = 5e-3, label = "var _cons")
  expect_manual_row_approx(fit, "cov\\(1\\.urban", c(-0.4058861, 0.1755414), tol = 5e-3, label = "cov")

  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_output_match(icc, "Conditional intraclass correlation")
  expect_manual_row_approx(icc, "^\\s*district\\s+", c(0.1059201, 0.0314045, 0.058246, 0.1849518), tol = 2e-3, label = "icc")
})

test_that("ME manual 015 melogit postestimation: Example 5 towerlondon.dta 3-level ICC matches manual", {
  res <- run_manual_example(
    c(
      'use "towerlondon.dta", clear',
      'display "FIT_BEGIN"',
      'melogit dtlm difficulty i.group || family: || subject:',
      'display "ICC_BEGIN"',
      'estat icc'
    ),
    data = "towerlondon"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "ICC_BEGIN")
  expect_manual_row_approx(fit, "Wald chi2\\(3\\)\\s*=", 74.90, tol = 0.5, label = "Wald")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -305.12041, tol = 1e-2, label = "ll")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(0.5692105, 0.5215654), tol = 5e-3, occurrence = 1L, label = "family var")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(1.137917, 0.6854853), tol = 5e-3, occurrence = 2L, label = "subject var")

  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_row_approx(icc, "^\\s*family\\s+", c(0.1139105, 0.0997727, 0.0181851, 0.4715289), tol = 3e-3, label = "family icc")
  expect_manual_row_approx(icc, "^\\s*subject\\|family\\s+", c(0.3416307, 0.0889471, 0.192923, 0.5297291), tol = 3e-3, label = "subject icc")
})
