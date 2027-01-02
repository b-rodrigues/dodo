# Stata 19 Structural Equation Modeling Reference Manual — Example 18
# https://www.stata.com/manuals/semexample18.pdf
#
# Latent growth model (sem_lcm.dta)

test_that("SEM Example 18: latent growth curve model", {
  res <- run_manual_example(
    c(
      'use "sem_lcm.dta", clear',
      "sem (lncrime0 <- Intercept@1 Slope@0 _cons@0) (lncrime1 <- Intercept@1 Slope@1 _cons@0) (lncrime2 <- Intercept@1 Slope@2 _cons@0) (lncrime3 <- Intercept@1 Slope@3 _cons@0), latent(Intercept Slope) var(e.lncrime0@var e.lncrime1@var e.lncrime2@var e.lncrime3@var) means(Intercept Slope)",
      'display "EX18_LL=" %16.8f e(ll)',
      'display "EX18_CHI2=" %12.4f e(chi2_ms)',
      'display "EX18_DF=" e(df_ms)',
      'display "EX18_P=" %12.6f e(p_ms)'
    ),
    data = "sem_lcm"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX18_LL", -1033.9037, tol = 0.05)
  expect_manual_num_approx(res, "EX18_CHI2", 16.25, tol = 0.05)
  expect_manual_num_approx(res, "EX18_DF", 8, tol = 0)
  expect_manual_num_approx(res, "EX18_P", 0.0390, tol = 2e-3)
  expect_manual_row_approx(res, "mean\\(Inter", c(5.337915, 0.0407501), tol = 2e-3, label = "mean(Intercept)")
  expect_manual_row_approx(res, "mean\\(Slope\\)", c(0.1426952, 0.0104574), tol = 2e-3, label = "mean(Slope)")
  expect_manual_row_approx(res, "var\\(e\\.lncr", c(0.0981956, 0.0051826), tol = 2e-3, occurrence = 1L, label = "var(e.lncrime0)")
  expect_manual_row_approx(res, "var\\(Interc", c(0.527409, 0.0446436), tol = 5e-3, label = "var(Intercept)")
  expect_manual_row_approx(res, "var\\(Slope\\)", c(0.0196198, 0.0031082), tol = 2e-3, label = "var(Slope)")
  expect_manual_row_approx(res, "Slope\\)", c(-0.034316, 0.0088848), tol = 2e-3, label = "cov(Intercept,Slope)")
})
