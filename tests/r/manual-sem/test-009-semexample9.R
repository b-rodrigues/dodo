# Stata 19 Structural Equation Modeling Reference Manual — Example 9
# https://www.stata.com/manuals/semexample9.pdf
#
# Structural model with measurement component (sem_sm2.dta, Wheaton et al. 1977)

test_that("SEM Example 9: Wheaton structural + measurement model and mindices", {
  res <- run_manual_example(
    c(
      'use "sem_sm2.dta", clear',
      "ssd describe",
      "notes",
      'display "EX9_M1"',
      "sem (anomia67 pwless67 <- Alien67) (anomia71 pwless71 <- Alien71) (Alien67 <- SES) (Alien71 <- Alien67 SES) (SES -> educ66 occstat66)",
      'display "M1_LL=" %16.8f e(ll)',
      'display "M1_CHI2=" %12.4f e(chi2_ms)',
      'display "M1_DF=" e(df_ms)',
      'display "EX9_MI"',
      "estat mindices",
      'display "EX9_M2"',
      "sem (anomia67 pwless67 <- Alien67) (anomia71 pwless71 <- Alien71) (Alien67 <- SES) (Alien71 <- Alien67 SES) (SES -> educ66 occstat66), cov(e.anomia67*e.anomia71) cov(e.pwless67*e.pwless71)",
      'display "M2_LL=" %16.8f e(ll)',
      'display "M2_CHI2=" %12.4f e(chi2_ms)',
      'display "M2_DF=" e(df_ms)',
      'display "M2_P=" %12.6f e(p_ms)'
    ),
    data = "sem_sm2"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "EX9_M1", "EX9_MI")
  expect_manual_num_approx(res, "M1_LL", -15246.469, tol = 0.05)
  expect_manual_num_approx(res, "M1_CHI2", 71.62, tol = 0.1)
  expect_manual_num_approx(res, "M1_DF", 6, tol = 0)
  expect_manual_row_approx(m1, "^\\s*SES\\s+", c(-0.6140404, 0.0562407, -10.92), tol = 5e-3, occurrence = 1L, label = "Alien67<-SES")
  expect_manual_row_approx(m1, "^\\s{4,}Alien67\\s+", c(0.7046342, 0.0533512, 13.21), tol = 5e-3, occurrence = 1L, label = "Alien71<-Alien67")
  expect_manual_row_approx(m1, "^\\s*SES\\s+", c(-0.1744153, 0.0542489, -3.22), tol = 5e-3, occurrence = 2L, label = "Alien71<-SES")

  mi <- manual_section(res, "EX9_MI", "EX9_M2")
  expect_manual_row_approx(mi, "cov\\(e\\.anomia67,e\\.anomia71\\)", c(63.786, 1, 0.00, 1.951578, 0.5069627), tol = 0.5, label = "MI anomia67-71")
  expect_manual_row_approx(mi, "cov\\(e\\.pwless67,e\\.pwless71\\)", c(37.357, 1, 0.00, 1.159123, 0.341162), tol = 0.5, label = "MI pwless67-71")

  m2 <- manual_section(res, "EX9_M2")
  expect_manual_num_approx(res, "M2_LL", -15213.046, tol = 0.05)
  expect_manual_num_approx(res, "M2_CHI2", 4.78, tol = 0.05)
  expect_manual_num_approx(res, "M2_DF", 4, tol = 0)
  expect_manual_num_approx(res, "M2_P", 0.3111, tol = 5e-3)
  expect_manual_row_approx(m2, "e\\.anomia71\\)", c(1.622024, 0.3154267, 5.14), tol = 2e-2, label = "cov(e.anomia67,e.anomia71)")
  expect_manual_row_approx(m2, "e\\.pwless71\\)", c(0.3399961, 0.2627541, 1.29), tol = 2e-2, label = "cov(e.pwless67,e.pwless71)")
})
