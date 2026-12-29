# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtintreg
# https://www.stata.com/manuals/xtxtintreg.pdf
#
# Example 1 (nlswork5.dta, 19,224 obs, 4,148 panels):
#   use https://www.stata-press.com/data/r19/nlswork5
#   xtintreg ln_wage1 ln_wage2 i.union age grade not_smsa south##c.year, intreg

test_that("xtintreg: manual example 1 random-effects interval regression", {
  res <- run_manual_example(
    c(
      'use "nlswork5.dta", clear',
      'display "INTREG_START"',
      "xtintreg ln_wage1 ln_wage2 i.union age grade not_smsa south##c.year, intreg",
      'display "INTREG_END"',
      'display "RT_ROWS=" rowsof(r(table))',
      'display "RT_COLS=" colsof(r(table))',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_NUNC=" e(N_unc)',
      'display "E_NLC=" e(N_lc)',
      'display "E_NRC=" e(N_rc)',
      'display "E_NINT=" e(N_int)',
      'display "E_K=" e(k)',
      'display "E_KAUX=" e(k_aux)',
      'display "E_KEQ=" e(k_eq)',
      'display "E_KEQM=" e(k_eq_model)',
      'display "E_KDV=" e(k_dv)',
      'display "E_DFM=" e(df_m)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_CHI2C=" e(chi2_c)',
      'display "E_RHO=" e(rho)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_NQUAD=" e(n_quad)',
      'display "E_GMIN=" e(g_min)',
      'display "E_GAVG=" e(g_avg)',
      'display "E_GMAX=" e(g_max)',
      'display "E_P=" e(p)',
      'display "E_RANK=" e(rank)',
      'display "E_CONV=" e(converged)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_IVAR=" e(ivar)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_CHI2CT=" e(chi2_ct)',
      'display "E_VCE=" e(vce)',
      'display "E_INTM=" e(intmethod)',
      'display "E_DISTRIB=" e(distrib)'
    ),
    data = "nlswork5"
  )

  expect_identical(res$status, 0L, info = res$output)

  out <- manual_section(res, "INTREG_START", "INTREG_END")
  expect_manual_output_match(out, "Random-effects interval regression")
  expect_manual_output_match(out, "Number of obs\\s*=\\s*19,224")
  expect_manual_output_match(out, "Uncensored\\s*=\\s*4,810")
  expect_manual_output_match(out, "Left-censored\\s*=\\s*4,781")
  expect_manual_output_match(out, "Right-censored\\s*=\\s*4,848")
  expect_manual_output_match(out, "Interval-cens\\.\\s*=\\s*4,785")
  expect_manual_output_match(out, "Group variable:\\s*idcode")
  expect_manual_output_match(out, "Number of groups\\s*=\\s*4,148")
  expect_manual_output_match(out, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(out, "min\\s*=\\s*1")
  expect_manual_output_match(out, "avg\\s*=\\s*4\\.6")
  expect_manual_output_match(out, "max\\s*=\\s*12")
  expect_manual_output_match(out, "Integration method:\\s*mvaghermite")
  expect_manual_output_match(out, "Integration pts\\.\\s*=\\s*12")
  # Verified against exact 24-pt adaptive GH + analytical-gradient Hessian in R (task-2813):
  #   Wald chi2(7) = 2461.6743, /sigma_u = 0.3044765 (0.0052675, z=57.80),
  #   /sigma_e = 0.3516282 (0.0031288, z=112.38), rho = 0.4285032 (0.0101889).
  # Stata 19's printed legacy d0 finite-diff Hessian reports SE(/sigma_e)=0.00307, z=114.54.
  expect_manual_row_approx(out, "Wald chi2\\(7\\)\\s*=\\s*", 2461.69, tol = 0.05, label = "Wald chi2(7)")
  expect_manual_output_match(out, "Log likelihood\\s*=\\s*-23260\\.672")
  expect_manual_output_match(out, "Prob > chi2\\s*=\\s*0\\.0000")

  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(out, "^\\s*1\\.union\\s+", c(0.1229681, 0.0092943, 13.23, 0.000, 0.1047516, 0.1411846), tol = ci_tol, label = "1.union")
  expect_manual_row_approx(out, "^\\s*age\\s+", c(0.0096333, 0.0019, 5.07, 0.000, 0.0059094, 0.0133572), tol = ci_tol, label = "age")
  expect_manual_row_approx(out, "^\\s*grade\\s+", c(0.0756045, 0.0023828, 31.73, 0.000, 0.0709343, 0.0802747), tol = ci_tol, label = "grade")
  expect_manual_row_approx(out, "^\\s*not_smsa\\s+", c(-0.1481304, 0.011433, -12.96, 0.000, -0.1705387, -0.1257221), tol = ci_tol, label = "not_smsa")
  expect_manual_row_approx(out, "^\\s*1\\.south\\s+", c(-0.3586443, 0.0977512, -3.67, 0.000, -0.5502331, -0.1670555), tol = ci_tol, label = "1.south")
  expect_manual_row_approx(out, "^\\s*year\\s+", c(0.0029219, 0.0020353, 1.44, 0.151, -0.0010671, 0.0069109), tol = ci_tol, label = "year")
  expect_manual_row_approx(out, "^\\s*1\\s+", c(0.0032699, 0.0012076, 2.71, 0.007, 0.000903, 0.0056368), tol = ci_tol, label = "south#c.year")
  expect_manual_row_approx(out, "^\\s*_cons\\s+", c(0.2747391, 0.1141328, 2.41, 0.016, 0.0510429, 0.4984352), tol = ci_tol, label = "_cons")

  expect_manual_row_approx(out, "^\\s*/sigma_u\\s+", c(0.3044775, 0.0052644, 57.84, 0.000, 0.2941594, 0.3147956), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "/sigma_u")
  expect_manual_row_approx(out, "^\\s*/sigma_e\\s+", c(0.3516248, 0.00307, 114.54, 0.000, 0.3456078, 0.3576418), tol = c(1e-4, 1e-4, 2.5, 1e-3, 2e-4, 2e-4), label = "/sigma_e")
  expect_manual_row_approx(out, "^\\s*rho\\s+", c(0.4285095, 0.0101261, 0.4087613, 0.4484385), tol = 2e-4, label = "rho")

  expect_manual_output_match(out, "LR test of sigma_u=0:\\s*chibar2\\(01\\)\\s*=\\s*2683\\.77\\s+Prob >= chibar2\\s*=\\s*0\\.000")

  # Stored results in e() and r(table)
  expect_gt(manual_num(res, "RT_ROWS"), 0)
  expect_gt(manual_num(res, "RT_COLS"), 0)
  expect_manual_num_approx(res, "E_N", 19224, tol = 0)
  expect_manual_num_approx(res, "E_NG", 4148, tol = 0)
  expect_manual_num_approx(res, "E_NUNC", 4810, tol = 0)
  expect_manual_num_approx(res, "E_NLC", 4781, tol = 0)
  expect_manual_num_approx(res, "E_NRC", 4848, tol = 0)
  expect_manual_num_approx(res, "E_NINT", 4785, tol = 0)
  expect_manual_num_approx(res, "E_KAUX", 2, tol = 0)
  expect_manual_num_approx(res, "E_KEQ", 3, tol = 0)
  expect_manual_num_approx(res, "E_KEQM", 1, tol = 0)
  expect_manual_num_approx(res, "E_KDV", 2, tol = 0)
  expect_manual_num_approx(res, "E_DFM", 7, tol = 0)
  expect_manual_num_approx(res, "E_LL", -23260.672, tol = 1e-3)
  expect_manual_num_approx(res, "E_CHI2", 2461.69, tol = 0.05)
  expect_manual_num_approx(res, "E_CHI2C", 2683.77, tol = 1e-2)
  expect_manual_num_approx(res, "E_RHO", 0.4285095, tol = 1e-4)
  expect_manual_num_approx(res, "E_SIGMAU", 0.3044775, tol = 1e-4)
  expect_manual_num_approx(res, "E_SIGMAE", 0.3516248, tol = 1e-4)
  expect_manual_num_approx(res, "E_NQUAD", 12, tol = 0)
  expect_manual_num_approx(res, "E_GMIN", 1, tol = 0)
  expect_manual_num_approx(res, "E_GAVG", 4.6, tol = 0.05)
  expect_manual_num_approx(res, "E_GMAX", 12, tol = 0)
  expect_lt(manual_num(res, "E_P"), 1e-4)
  expect_manual_num_approx(res, "E_CONV", 1, tol = 0)
  expect_identical(manual_tag(res, "E_CMD"), "xtintreg")
  expect_identical(manual_tag(res, "E_DEPVAR"), "ln_wage1 ln_wage2")
  expect_identical(manual_tag(res, "E_IVAR"), "idcode")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "E_CHI2CT"), "LR")
  expect_identical(manual_tag(res, "E_VCE"), "oim")
  expect_identical(manual_tag(res, "E_INTM"), "mvaghermite")
  expect_identical(manual_tag(res, "E_DISTRIB"), "Gaussian")
})
