# Stata 19 Structural Equation Modeling Reference Manual — Example 35g
# https://www.stata.com/manuals/semexample35g.pdf
#
# Ordered probit and ordered logit measurement models (gsem_issp93.dta)

test_that("SEM Example 35g: ordered probit and ordered logit factor models", {
  res <- run_manual_example(
    c(
      'use "gsem_issp93.dta", clear',
      'display "EX35_OP"',
      "gsem (y1 y2 y3 y4 <- SciAtt), oprobit",
      'display "OP_LL=" %16.8f e(ll)',
      'display "EX35_OL"',
      "gsem (y1 y2 y3 y4 <- SciAtt), ologit",
      'display "OL_LL=" %16.8f e(ll)'
    ),
    data = "gsem_issp93"
  )

  expect_identical(res$status, 0L, info = res$output)

  op <- manual_section(res, "EX35_OP", "EX35_OL")
  expect_manual_num_approx(res, "OP_LL", -5039.823, tol = 0.2)
  expect_manual_row_approx(op, "^\\s*SciAtt\\s+", c(1.424366, 0.2126574), tol = 0.03, occurrence = 2L, label = "op y2")
  expect_manual_row_approx(op, "^\\s*SciAtt\\s+", c(1.283359, 0.1797557), tol = 0.03, occurrence = 3L, label = "op y3")
  expect_manual_row_approx(op, "var\\(SciAtt\\)", c(0.5265523, 0.0979611), tol = 0.03, label = "op var(SciAtt)")

  ol <- manual_section(res, "EX35_OL")
  expect_manual_num_approx(res, "OL_LL", -5035.0352, tol = 0.2)
  expect_manual_row_approx(ol, "^\\s*SciAtt\\s+", c(1.394767, 0.2065479), tol = 0.03, occurrence = 2L, label = "ol y2")
  expect_manual_row_approx(ol, "var\\(SciAtt\\)", c(1.715641, 0.3207998), tol = 0.08, label = "ol var(SciAtt)")
})
