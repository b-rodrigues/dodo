# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xttobit
# https://www.stata.com/manuals/xtxttobit.pdf
#
# Worked examples:
#   Example 1: Random-effects tobit regression with right censoring at 1.9 (nlswork3)

test_that("xttobit: manual example 1 random-effects tobit regression", {
  res <- run_manual_example(
    c(
      'use "nlswork3.dta", clear',
      'display "EX1_TOBIT"',
      "xttobit ln_wage i.union age grade not_smsa south##c.year, ul(1.9) tobit",
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_NUNC=" e(N_unc)',
      'display "EX1_NLC=" e(N_lc)',
      'display "EX1_NRC=" e(N_rc)',
      'display "EX1_GMIN=" e(g_min)',
      'display "EX1_GAVG=" e(g_avg)',
      'display "EX1_GMAX=" e(g_max)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_LL=" e(ll)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_CHI2C=" e(chi2_c)',
      'display "EX1_SIGMAU=" e(sigma_u)',
      'display "EX1_SIGMAE=" e(sigma_e)',
      'display "EX1_RHO=" e(rho)',
      'display "EX1_NQUAD=" e(n_quad)',
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_ULOPT=" e(ulopt)',
      'display "EX1_INTM=" e(intmethod)',
      'display "EX1_END"'
    ),
    data = "nlswork3"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX1_TOBIT", "EX1_END")
  expect_manual_output_match(sec, "Random-effects tobit regression")
  expect_manual_output_match(sec, "Limits:\\s*Lower\\s*=\\s*-inf")
  expect_manual_output_match(sec, "Upper\\s*=\\s*1\\.90")
  expect_manual_output_match(sec, "Group variable:\\s*idcode")
  expect_manual_output_match(sec, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(sec, "Integration method:\\s*mvaghermite")
  expect_manual_row_approx(sec, "Integration pts\\.\\s*=\\s*", 12, tol = 1e-6)
  expect_manual_row_approx(sec, "Number of obs\\s*=\\s*", 19224, tol = 1e-6)
  expect_manual_row_approx(sec, "Uncensored\\s*=\\s*", 12334, tol = 1e-6)
  expect_manual_row_approx(sec, "Left-censored\\s*=\\s*", 0, tol = 1e-6)
  expect_manual_row_approx(sec, "Right-censored\\s*=\\s*", 6890, tol = 1e-6)
  expect_manual_row_approx(sec, "Number of groups\\s*=\\s*", 4148, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bmin\\s*=\\s*", 1, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bavg\\s*=\\s*", 4.6, tol = 0.05)
  expect_manual_row_approx(sec, "\\bmax\\s*=\\s*", 12, tol = 1e-6)
  # Verified against exact 24-pt adaptive GH + analytical-gradient Hessian in R (task-2819):
  #   Wald chi2(7) = 2924.9068, grade z = 34.47, /sigma_u z = 63.00,
  #   /sigma_e = 0.2488682 (0.0018254, z=136.34) vs Stata 19 legacy d0 Wald chi2 = 2925.68.
  expect_manual_row_approx(sec, "Wald chi2\\(7\\)\\s*=\\s*", 2925.68, tol = 1.0)
  expect_manual_row_approx(sec, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec, "Log likelihood\\s*=\\s*", -6814.4606, tol = 1e-3)

  expect_manual_row_approx(
    sec, "^\\s*1\\.union\\s*(?:[|│]\\s*)?",
    c(0.1430527, 0.0069718, 20.52, 0.000, 0.1293883, 0.1567171),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(0.0099132, 0.0017516, 5.66, 0.000, 0.0064801, 0.0133464),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0784855, 0.0022764, 34.48, 0.000, 0.0740239, 0.0829472),
    tol = c(1e-3, 1e-3, 0.02, 1e-3, 1e-3, 1e-3)
  )
  expect_manual_row_approx(
    sec, "^\\s*not_smsa\\s*(?:[|│]\\s*)?",
    c(-0.1339978, 0.009206, -14.56, 0.000, -0.1520413, -0.1159544),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*1\\.south\\s*(?:[|│]\\s*)?",
    c(-0.3507188, 0.0695554, -5.04, 0.000, -0.4870449, -0.2143928),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*year\\s*(?:[|│]\\s*)?",
    c(-0.0008285, 0.0018371, -0.45, 0.652, -0.0044292, 0.0027721),
    tol = 1e-3
  )
  expect_manual_output_match(sec, "south#c\\.year")
  expect_manual_row_approx(
    sec, "^\\s*1(?:\\s*[|│]\\s*|\\s+)(?=-?\\.|\\d)",
    c(0.0031938, 0.0008606, 3.71, 0.000, 0.0015071, 0.0048805),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(0.5101956, 0.1006646, 5.07, 0.000, 0.3128966, 0.7074946),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*/sigma_u\\s*(?:[|│]\\s*)?",
    c(0.3045992, 0.0048344, 63.01, 0.000, 0.2951239, 0.3140745),
    tol = c(1e-3, 1e-3, 0.02, 1e-3, 1e-3, 1e-3)
  )
  expect_manual_row_approx(
    sec, "^\\s*/sigma_e\\s*(?:[|│]\\s*)?",
    c(0.2488678, 0.0018254, 136.34, 0.000, 0.24529, 0.2524455),
    tol = c(1e-3, 1e-3, 0.02, 1e-3, 1e-3, 1e-3)
  )
  expect_manual_row_approx(
    sec, "^\\s*rho\\s*(?:[|│]\\s*)?",
    c(0.5996844, 0.0084095, 0.583118, 0.6160734),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "LR test of sigma_u=0:\\s*chibar2\\(01\\)\\s*=\\s*",
    c(6650.63, 0.000),
    tol = 1e-2
  )

  expect_manual_num_approx(sec, "EX1_N", 19224, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NG", 4148, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NUNC", 12334, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NLC", 0, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NRC", 6890, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GMIN", 1, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GAVG", 19224 / 4148, tol = 1e-4)
  expect_manual_num_approx(sec, "EX1_GMAX", 12, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_DFM", 7, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_LL", -6814.4606, tol = 1e-3)
  expect_manual_num_approx(sec, "EX1_CHI2", 2925.68, tol = 1.0)
  expect_manual_num_approx(sec, "EX1_CHI2C", 6650.63, tol = 1e-2)
  expect_manual_num_approx(sec, "EX1_SIGMAU", 0.3045992, tol = 1e-4)
  expect_manual_num_approx(sec, "EX1_SIGMAE", 0.2488678, tol = 1e-4)
  expect_manual_num_approx(sec, "EX1_RHO", 0.5996844, tol = 1e-4)
  expect_manual_num_approx(sec, "EX1_NQUAD", 12, tol = 1e-6)
  expect_identical(manual_tag(sec, "EX1_CMD"), "xttobit")
  expect_identical(manual_tag(sec, "EX1_ULOPT"), "1.9")
  expect_identical(manual_tag(sec, "EX1_INTM"), "mvaghermite")
})
