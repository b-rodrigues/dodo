# Stata 19 Structural Equation Modeling Reference Manual — Example 24
# https://www.stata.com/manuals/semexample24.pdf
#
# Reliability option (sem_rel.dta): reliability(x1 .5) and reliability(x1 .5 x2 .5)

test_that("SEM Example 24: reliability() option", {
  res <- run_manual_example(
    c(
      'use "sem_rel.dta", clear',
      "summarize",
      'display "EX24_B"',
      "sem (y <- x1)",
      'display "B_LL=" %16.8f e(ll)',
      'display "EX24_R1"',
      "sem (x1<-X) (y<-X), reliability(x1 .5)",
      'display "R1_LL=" %16.8f e(ll)',
      'display "EX24_R2"',
      "sem (x1 x2<-X) (y<-X), reliability(x1 .5 x2 .5)",
      'display "R2_LL=" %16.8f e(ll)',
      'display "R2_CHI2=" %12.4f e(chi2_ms)',
      'display "R2_DF=" e(df_ms)',
      'display "R2_P=" %12.6f e(p_ms)'
    ),
    data = "sem_rel"
  )

  expect_identical(res$status, 0L, info = res$output)

  b <- manual_section(res, "EX24_B", "EX24_R1")
  expect_manual_num_approx(res, "B_LL", -11629.745, tol = 0.05)
  expect_manual_row_approx(b, "^\\s*x1\\s+", c(3.54976, 0.1031254, 34.42), tol = 1e-2, label = "baseline x1")

  r1 <- manual_section(res, "EX24_R1", "EX24_R2")
  expect_manual_num_approx(res, "R1_LL", -11629.745, tol = 0.05)
  expect_manual_row_approx(r1, "^\\s*X\\s+", c(7.09952, 0.352463, 20.14), tol = 2e-2, occurrence = 2L, label = "r1 y<-X")
  expect_manual_row_approx(r1, "var\\(e\\.x1\\)", 100.1036, tol = 0.1, label = "var(e.x1)")
  expect_manual_row_approx(r1, "var\\(X\\)", c(100.1036, 8.060038), tol = 0.2, label = "var(X)")

  r2 <- manual_section(res, "EX24_R2")
  expect_manual_num_approx(res, "R2_LL", -16258.4, tol = 0.05)
  expect_manual_num_approx(res, "R2_CHI2", 0.59, tol = 0.02)
  expect_manual_num_approx(res, "R2_DF", 2, tol = 0)
  expect_manual_num_approx(res, "R2_P", 0.7430, tol = 5e-3)
  expect_manual_row_approx(r2, "^\\s*X\\s+", c(1.030101, 0.0417346), tol = 1e-2, occurrence = 2L, label = "r2 x2<-X")
  expect_manual_row_approx(r2, "^\\s*X\\s+", c(7.031299, 0.2484176), tol = 2e-2, occurrence = 3L, label = "r2 y<-X")
})
