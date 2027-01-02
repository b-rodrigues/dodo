# Stata 19 Structural Equation Modeling Reference Manual — Example 30g
# https://www.stata.com/manuals/semexample30g.pdf
#
# Two-level measurement model (gsem_cfa.dta)

test_that("SEM Example 30g: two-level generalized measurement model", {
  res <- run_manual_example(
    c(
      'use "gsem_cfa.dta", clear',
      'display "EX30_M1"',
      "gsem (MathAb M1[school] -> q1-q8), logit",
      'display "M1_LL=" %16.8f e(ll)',
      'display "EX30_M2"',
      "gsem (MathAb M1[school] -> q1@1 q2@c2 q3@c3 q4@c4 q5@c5 q6@c6 q7@c7 q8@c8), logit",
      'display "M2_LL=" %16.8f e(ll)'
    ),
    data = "gsem_cfa"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "EX30_M1", "EX30_M2")
  expect_manual_num_approx(res, "M1_LL", -2630.2063, tol = 0.2)
  expect_manual_row_approx(m1, "M1\\[school\\]\\)", c(0.2121216, 0.1510032), tol = 0.05, label = "m1 var(M1[school])")
  expect_manual_row_approx(m1, "var\\(MathAb\\)", c(0.2461246, 0.1372513), tol = 0.05, label = "m1 var(MathAb)")

  m2 <- manual_section(res, "EX30_M2")
  expect_manual_num_approx(res, "M2_LL", -2633.5922, tol = 0.2)
  expect_manual_row_approx(m2, "M1\\[school\\]\\)", c(0.1719347, 0.1150138), tol = 0.05, label = "m2 var(M1[school])")
  expect_manual_row_approx(m2, "var\\(MathAb\\)", c(2.062489, 0.6900045), tol = 0.15, label = "m2 var(MathAb)")
})
