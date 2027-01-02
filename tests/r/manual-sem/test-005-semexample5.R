# Stata 19 Structural Equation Modeling Reference Manual — Example 5
# https://www.stata.com/manuals/semexample5.pdf
#
# Modification indices (estat mindices) on sem_2fmm.dta

test_that("SEM Example 5: estat mindices", {
  res <- run_manual_example(
    c(
      'use "sem_2fmm.dta", clear',
      "sem (Affective -> a1 a2 a3 a4 a5) (Cognitive -> c1 c2 c3 c4 c5), cov(Affective*Cognitive@0)",
      "estat mindices"
    ),
    data = "sem_2fmm"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*Cognitive\\s+", c(8.059, 1, 0.00, 0.1604476, 0.075774), tol = 0.05, label = "a5<-Cognitive")
  expect_manual_row_approx(res, "^\\s*Affective\\s+", c(5.885, 1, 0.02, 0.0580897, 0.087733), tol = 0.05, label = "c5<-Affective")
  expect_manual_row_approx(res, "cov\\(e\\.a3,e\\.a5\\)", c(25.232, 1, 0.00, 118.4674, 0.6681337), tol = 0.5, label = "cov(e.a3,e.a5)")
  expect_manual_row_approx(res, "cov\\(Affective,Cognitive\\)", c(128.482, 1, 0.00, 704.4469, 0.8094959), tol = 1.0, label = "cov(Affective,Cognitive)")
})
