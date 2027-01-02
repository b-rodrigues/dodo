# Stata 19 Structural Equation Modeling Reference Manual — Example 31g
# https://www.stata.com/manuals/semexample31g.pdf
#
# Two-factor generalized measurement model (logit + ologit) and estat sd (gsem_cfa.dta)

test_that("SEM Example 31g: two-factor logit/ologit measurement model and estat sd", {
  res <- run_manual_example(
    c(
      'use "gsem_cfa.dta", clear',
      'display "EX31_FIT"',
      "gsem (MathAb -> q1-q8, logit) (MathAtt -> att1-att5, ologit)",
      'display "EX31_LL=" %16.8f e(ll)',
      'display "EX31_SD"',
      "estat sd"
    ),
    data = "gsem_cfa"
  )

  expect_identical(res$status, 0L, info = res$output)

  f <- manual_section(res, "EX31_FIT", "EX31_SD")
  expect_manual_num_approx(res, "EX31_LL", -6394.3923, tol = 0.2)
  expect_manual_row_approx(f, "var\\(MathAb\\)", c(2.300652, 0.7479513), tol = 0.1, label = "var(MathAb)")
  expect_manual_row_approx(f, "var\\(MathAtt\\)", c(1.520854, 0.4077674), tol = 0.08, label = "var(MathAtt)")
  expect_manual_row_approx(f, "MathAtt\\)", c(0.8837681, 0.2204606, 4.01), tol = 0.05, label = "cov(MathAb,MathAtt)")

  sdsec <- manual_section(res, "EX31_SD")
  expect_manual_row_approx(sdsec, "sd\\(MathAb\\)", c(1.51679, 0.2465573), tol = 0.05, label = "sd(MathAb)")
  expect_manual_row_approx(sdsec, "sd\\(MathAtt\\)", c(1.233229, 0.1653251), tol = 0.05, label = "sd(MathAtt)")
  expect_manual_row_approx(sdsec, "MathAtt\\)", c(0.4724644, 0.0649541), tol = 0.02, label = "corr(MathAb,MathAtt)")
})
