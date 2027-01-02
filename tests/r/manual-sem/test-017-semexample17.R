# Stata 19 Structural Equation Modeling Reference Manual — Example 17
# https://www.stata.com/manuals/semexample17.pdf
#
# Correlated uniqueness model (sem_cu1.dta) using covstructure()

test_that("SEM Example 17: correlated uniqueness model with covstructure()", {
  res <- run_manual_example(
    c(
      'use "sem_cu1.dta", clear',
      "ssd describe",
      "notes",
      "sem (Par -> par_i par_c par_o) (Szt -> szt_i szt_c szt_o) (Szd -> szd_i szd_c szd_o), covstr(e.par_i e.szt_i e.szd_i, unstructured) covstr(e.par_c e.szt_c e.szd_c, unstructured) covstr(e.par_o e.szt_o e.szd_o, unstructured) standardized",
      'display "EX17_LL=" %16.8f e(ll)',
      'display "EX17_CHI2=" %12.4f e(chi2_ms)',
      'display "EX17_DF=" e(df_ms)',
      'display "EX17_P=" %12.6f e(p_ms)'
    ),
    data = "sem_cu1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX17_LL", -9879.9961, tol = 0.05)
  expect_manual_num_approx(res, "EX17_CHI2", 14.37, tol = 0.1)
  expect_manual_num_approx(res, "EX17_DF", 15, tol = 0)
  expect_manual_num_approx(res, "EX17_P", 0.4976, tol = 5e-3)
  expect_manual_row_approx(res, "^\\s*Par\\s+", c(0.7119709, 0.0261858), tol = 5e-3, occurrence = 1L, label = "par_i Par")
  expect_manual_row_approx(res, "^\\s*Szd\\s+", c(0.8715597, 0.0155875), tol = 5e-3, occurrence = 3L, label = "szd_o Szd")
  expect_manual_row_approx(res, "cov\\(Par,Szt\\)", c(0.3806759, 0.045698), tol = 5e-3, label = "cov(Par,Szt)")
  expect_manual_row_approx(res, "cov\\(Szt,Szd\\)", c(0.3103837, 0.0466126), tol = 5e-3, label = "cov(Szt,Szd)")
})
