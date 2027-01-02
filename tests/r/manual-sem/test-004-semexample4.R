# Stata 19 Structural Equation Modeling Reference Manual — Example 4
# https://www.stata.com/manuals/semexample4.pdf
#
# Goodness-of-fit statistics (estat gof, stats(all)) on sem_2fmm.dta

test_that("SEM Example 4: estat gof, stats(all)", {
  res <- run_manual_example(
    c(
      'use "sem_2fmm.dta", clear',
      "sem (Affective -> a1 a2 a3 a4 a5) (Cognitive -> c1 c2 c3 c4 c5)",
      "estat gof, stats(all)",
      'display "GOF_CHI2_MS=" %12.4f r(chi2_ms)',
      'display "GOF_DF_MS=" r(df_ms)',
      'display "GOF_CHI2_BS=" %12.4f r(chi2_bs)',
      'display "GOF_DF_BS=" r(df_bs)',
      'display "GOF_RMSEA=" %12.5f r(rmsea)',
      'display "GOF_LB90=" %12.5f r(lb90_rmsea)',
      'display "GOF_UB90=" %12.5f r(ub90_rmsea)',
      'display "GOF_PCLOSE=" %12.5f r(pclose)',
      'display "GOF_AIC=" %14.4f r(aic)',
      'display "GOF_BIC=" %14.4f r(bic)',
      'display "GOF_CFI=" %12.5f r(cfi)',
      'display "GOF_TLI=" %12.5f r(tli)',
      'display "GOF_SRMR=" %12.5f r(srmr)',
      'display "GOF_CD=" %12.5f r(cd)'
    ),
    data = "sem_2fmm"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "GOF_CHI2_MS", 88.879, tol = 0.05)
  expect_manual_num_approx(res, "GOF_DF_MS", 34, tol = 0)
  expect_manual_num_approx(res, "GOF_CHI2_BS", 2467.161, tol = 0.5)
  expect_manual_num_approx(res, "GOF_DF_BS", 45, tol = 0)
  expect_manual_num_approx(res, "GOF_RMSEA", 0.087, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_LB90", 0.065, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_UB90", 0.109, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_PCLOSE", 0.004, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_AIC", 19120.770, tol = 0.05)
  expect_manual_num_approx(res, "GOF_BIC", 19191.651, tol = 0.05)
  expect_manual_num_approx(res, "GOF_CFI", 0.977, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_TLI", 0.970, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_SRMR", 0.022, tol = 2e-3)
  expect_manual_num_approx(res, "GOF_CD", 0.995, tol = 2e-3)
})
