# Stata 19 Structural Equation Modeling Reference Manual — Example 44g
# https://www.stata.com/manuals/semexample44g.pdf
#
# Interval regression via gsem family(gaussian, udepvar(wage2)) (intregxmpl.dta)

test_that("SEM Example 44g: interval regression via gsem", {
  res <- run_manual_example(
    c(
      'use "intregxmpl.dta", clear',
      "gsem wage1 <- age c.age#c.age nev_mar rural school tenure, family(gaussian, udepvar(wage2))",
      'display "EX44_LL=" %16.8f e(ll)',
      'display "EX44_N=" e(N)'
    ),
    data = "intregxmpl"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX44_N", 488, tol = 0)
  expect_manual_num_approx(res, "EX44_LL", -856.33293, tol = 0.05)
  expect_manual_row_approx(res, "^\\s*rural\\s+", c(-3.043044, 0.7757324), tol = 0.02, label = "rural")
  expect_manual_row_approx(res, "^\\s*school\\s+", c(1.334721, 0.1357873), tol = 0.01, label = "school")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.8000664, 0.1045077), tol = 0.01, label = "tenure")
  expect_manual_row_approx(res, "var\\(e\\.wage1\\)", c(53.28454, 3.693076), tol = 0.1, label = "var(e.wage1)")
})
