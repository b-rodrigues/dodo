# Stata 19 Structural Equation Modeling Reference Manual — Example 11
# https://www.stata.com/manuals/semexample11.pdf
#
# estat framework, fitted (Bentler-Weeks matrices) on sem_mimic1.dta

test_that("SEM Example 11: estat framework, fitted", {
  res <- run_manual_example(
    c(
      'use "sem_mimic1.dta", clear',
      "sem (SubjSES -> s_income s_occpres s_socstat) (SubjSES <- income occpres) (s_income <- income) (s_occpres <- occpres)",
      "estat framework, fitted",
      'display "B_2_4=" %12.7f el(r(Beta), 2, 4)',
      'display "B_3_4=" %12.7f el(r(Beta), 3, 4)',
      'display "G_4_1=" %12.7f el(r(Gamma), 4, 1)',
      'display "PSI_1_1=" %12.7f el(r(Psi), 1, 1)',
      'display "PHI_1_1=" %12.7f el(r(Phi), 1, 1)',
      'display "PHI_2_2=" %12.7f el(r(Phi), 2, 2)',
      'display "SIGMA_1_1=" %12.7f el(r(Sigma), 1, 1)',
      'display "MU_1_1=" %12.7f el(r(mu), 1, 1)'
    ),
    data = "sem_mimic1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Endogenous variables on endogenous variables")
  expect_manual_output_match(res, "Endogenous variables on exogenous variables")
  expect_manual_output_match(res, "Covariances of error variables")
  expect_manual_output_match(res, "Fitted covariances of observed and latent variables")
  expect_manual_num_approx(res, "B_2_4", 0.783781, tol = 2e-3)
  expect_manual_num_approx(res, "B_3_4", 1.195539, tol = 2e-3)
  expect_manual_num_approx(res, "G_4_1", 0.0538025, tol = 2e-3)
  expect_manual_num_approx(res, "PSI_1_1", 0.2292697, tol = 2e-3)
  expect_manual_num_approx(res, "PHI_1_1", 4.820021, tol = 0.02)
  expect_manual_num_approx(res, "PHI_2_2", 451.6628, tol = 0.5)
  expect_manual_num_approx(res, "SIGMA_1_1", 0.4478609, tol = 5e-3)
  expect_manual_num_approx(res, "MU_1_1", 1.548, tol = 5e-3)
})
