# Stata 19 Structural Equation Modeling Reference Manual — Example 40g
# https://www.stata.com/manuals/semexample40g.pdf
#
# Crossed random-effects model (gsem_fifeschool.dta)

test_that("SEM Example 40g: crossed random-effects model (Laplace)", {
  res <- run_manual_example(
    c(
      'use "gsem_fifeschool.dta", clear',
      "gsem (attain <- i.sex M1[pid] M2[sid])",
      'display "EX40_LL=" %16.8f e(ll)',
      'display "EX40_N=" e(N)'
    ),
    data = "gsem_fifeschool"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX40_N", 3435, tol = 0)
  expect_manual_num_approx(res, "EX40_LL", -8561.7354, tol = 0.5)
  expect_manual_row_approx(res, "1\\.sex", c(0.4986152, 0.0982634), tol = 0.02, label = "1.sex")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(5.257372, 0.1813785), tol = 0.05, label = "_cons")
  expect_manual_row_approx(res, "M1\\[pid\\]\\)", c(1.104316, 0.2022595), tol = 0.05, label = "var(M1[pid])")
  expect_manual_row_approx(res, "M2\\[sid\\]\\)", c(0.3457089, 0.160868), tol = 0.05, label = "var(M2[sid])")
  expect_manual_row_approx(res, "var\\(e\\.attain\\)", c(8.053437, 0.1990023), tol = 0.1, label = "var(e.attain)")
})
