# Stata 19 Structural Equation Modeling Reference Manual — Example 28g
# https://www.stata.com/manuals/semexample28g.pdf
#
# One-parameter logistic IRT (Rasch) model (gsem_cfa.dta)

test_that("SEM Example 28g: 1-PL IRT (Rasch) model via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_cfa.dta", clear',
      'display "EX28_U"',
      "gsem (MathAb -> (q1-q8)@1), logit",
      'display "U_LL=" %16.8f e(ll)',
      'display "EX28_C"',
      "gsem (MathAb -> (q1-q8)@b), logit var(MathAb@1) nodvheader",
      'display "C_LL=" %16.8f e(ll)',
      "predict pr*, pr",
      "predict ability, latent(MathAb)",
      "summarize pr1 pr2 pr3 ability"
    ),
    data = "gsem_cfa"
  )

  expect_identical(res$status, 0L, info = res$output)

  u <- manual_section(res, "EX28_U", "EX28_C")
  expect_manual_num_approx(res, "U_LL", -2650.9116, tol = 0.05)
  expect_manual_row_approx(u, "^\\s*_cons\\s+", c(0.0293252, 0.1047674), tol = 5e-3, occurrence = 1L, label = "q1 cons")
  expect_manual_row_approx(u, "^\\s*_cons\\s+", c(-0.5025012, 0.1068768), tol = 5e-3, occurrence = 2L, label = "q2 cons")
  expect_manual_row_approx(u, "var\\(MathAb\\)", c(0.7929701, 0.1025406), tol = 1e-2, label = "var(MathAb)")

  csec <- manual_section(res, "EX28_C")
  expect_manual_num_approx(res, "C_LL", -2650.9116, tol = 0.05)
  expect_manual_row_approx(csec, "^\\s*MathAb\\s+", c(0.8904887, 0.0575755), tol = 5e-3, occurrence = 1L, label = "common loading")
})
