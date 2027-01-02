# Stata 19 Structural Equation Modeling Reference Manual — Example 10
# https://www.stata.com/manuals/semexample10.pdf
#
# MIMIC model (sem_mimic1.dta): sem, estat residuals, normalized, estimates store, lrtest

test_that("SEM Example 10: MIMIC model, estat residuals, lrtest", {
  res <- run_manual_example(
    c(
      'use "sem_mimic1.dta", clear',
      "ssd describe",
      "notes",
      'display "EX10_M1"',
      "sem (SubjSES -> s_income s_occpres s_socstat) (SubjSES <- income occpres)",
      'display "M1_LL=" %16.8f e(ll)',
      'display "M1_CHI2=" %12.4f e(chi2_ms)',
      'display "M1_DF=" e(df_ms)',
      'display "EX10_RES"',
      "estat residuals, normalized",
      "estimates store mimic1",
      'display "EX10_M2"',
      "sem (SubjSES -> s_income s_occpres s_socstat) (SubjSES <- income occpres) (s_income <- income) (s_occpres <- occpres)",
      'display "M2_LL=" %16.8f e(ll)',
      'display "M2_CHI2=" %12.4f e(chi2_ms)',
      'display "M2_DF=" e(df_ms)',
      'display "M2_P=" %12.6f e(p_ms)',
      'display "EX10_LRT"',
      "lrtest mimic1 .",
      'display "LR_CHI2=" %12.4f r(chi2)',
      'display "LR_DF=" r(df)',
      'display "LR_P=" %12.6f r(p)'
    ),
    data = "sem_mimic1"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "EX10_M1", "EX10_RES")
  expect_manual_num_approx(res, "M1_LL", -3971.9236, tol = 0.05)
  expect_manual_num_approx(res, "M1_CHI2", 26.65, tol = 0.1)
  expect_manual_num_approx(res, "M1_DF", 4, tol = 0)
  expect_manual_row_approx(m1, "^\\s*income\\s+", c(0.082732, 0.0138498, 5.97), tol = 2e-3, label = "SubjSES<-income")
  expect_manual_row_approx(m1, "^\\s*occpres\\s+", c(0.0046275, 0.0012464, 3.71), tol = 1e-3, label = "SubjSES<-occpres")

  rs <- manual_section(res, "EX10_RES", "EX10_M2")
  expect_manual_output_match(rs, "Normalized covariance residuals")
  expect_manual_row_approx(rs, "^\\s*occpres\\s+", c(-1.221, 2.234, 0.074), tol = 0.05, occurrence = 2L, label = "norm cov resid occpres")

  m2 <- manual_section(res, "EX10_M2", "EX10_LRT")
  expect_manual_num_approx(res, "M2_LL", -3960.7111, tol = 0.05)
  expect_manual_num_approx(res, "M2_CHI2", 4.22, tol = 0.05)
  expect_manual_num_approx(res, "M2_DF", 2, tol = 0)
  expect_manual_num_approx(res, "M2_P", 0.1211, tol = 5e-3)
  expect_manual_row_approx(m2, "^\\s*income\\s+", c(0.0532425, 0.0142862, 3.73), tol = 2e-3, occurrence = 1L, label = "s_income<-income")
  expect_manual_row_approx(m2, "^\\s*occpres\\s+", c(0.0045201, 0.0013552, 3.34), tol = 1e-3, occurrence = 1L, label = "s_occpres<-occpres")

  expect_manual_num_approx(res, "LR_CHI2", 22.42, tol = 0.1)
  expect_manual_num_approx(res, "LR_DF", 2, tol = 0)
  expect_manual_num_approx(res, "LR_P", 0.0000, tol = 1e-3)
})
