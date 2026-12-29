# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtheckman
# https://www.stata.com/manuals/xtxtheckman.pdf
#
# Random-effects linear regression with endogenous sample selection.
# Parameterization:
#   y_{it} = x_{it}*beta + nu_{1i} + eps_{1it}
#   s_{it} = 1(z_{it}*alpha + nu_{2i} + eps_{2it} > 0)
#   (nu_{1i}, nu_{2i})' ~ N(0, [sigma_{1nu}^2, rho_nu*sigma_{1nu}*sigma_{2nu};
#                               rho_nu*sigma_{1nu}*sigma_{2nu}, sigma_{2nu}^2])
#   (eps_{1it}, eps_{2it})' ~ N(0, [sigma_1^2, rho*sigma_1; rho*sigma_1, 1])
# Integrated via 2D mean-variance adaptive Gauss-Hermite quadrature
# (`intmethod(mvaghermite)`, default `intpoints(7)`), default maximization
# `technique(bhhh 10 nr 2)`.
#
# Example 1: wagework.dta — `xtset personid year`,
#   `xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)`,
#   `margins, at(age=(30(5)70) tenure =(0 5))`, and `marginsplot`.

test_that("xtheckman: manual example 1 estimation and marginsplot", {
  res <- run_manual_example(
    c(
      'use "wagework.dta", clear',
      'display "XTSET_START"',
      "xtset personid year",
      'display "XTSET_END"',
      'display "EX1_START"',
      "xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_IVAR=" e(ivar)',
      'display "EX1_CHI2TYPE=" e(chi2type)',
      'display "EX1_REINT=" e(reintmethod)',
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_NSEL=" e(N_selected)',
      'display "EX1_NNONSEL=" e(N_nonselected)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_KAUX=" e(k_aux)',
      'display "EX1_KDV=" e(k_dv)',
      'display "EX1_NREQUAD=" e(n_requad)',
      'display "EX1_GMIN=" e(g_min)',
      'display "EX1_GAVG=" e(g_avg)',
      'display "EX1_GMAX=" e(g_max)',
      'display "EX1_LL=" e(ll)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_P=" e(p)',
      'display "EX1_CONV=" e(converged)',
      'display "EX1_B_W_AGE=" _b[wage:age]',
      'display "EX1_B_W_AGESQ=" _b[wage:c.age#c.age]',
      'display "EX1_B_W_TEN=" _b[wage:tenure]',
      'display "EX1_B_W_CONS=" _b[wage:_cons]',
      'display "EX1_B_S_AGE=" _b[working:age]',
      'display "EX1_B_S_AGESQ=" _b[working:c.age#c.age]',
      'display "EX1_B_S_MKT=" _b[working:market]',
      'display "EX1_B_S_CONS=" _b[working:_cons]',
      'display "EX1_END"',
      'display "MARGINS_START"',
      "margins, at(age=(30(5)70) tenure =(0 5))",
      "matrix MB = r(b)",
      'display "M_AGE30_T0=" MB[1,1]',
      'display "M_AGE30_T5=" MB[1,2]',
      'display "M_AGE70_T0=" MB[1,17]',
      'display "M_AGE70_T5=" MB[1,18]',
      "marginsplot",
      'graph export "xtheckman-ex1-margins.svg", replace',
      'display "MARGINS_END"'
    ),
    data = "wagework"
  )

  expect_identical(res$status, 0L, info = res$output)

  xt <- manual_section(res, "XTSET_START", "XTSET_END")
  expect_manual_output_match(xt, "Panel variable:\\s+personid \\(strongly balanced\\)")
  expect_manual_output_match(xt, "Time variable:\\s+year, 2013 to 2016")
  expect_manual_output_match(xt, "Delta:\\s+1 unit")

  ex1 <- manual_section(res, "EX1_START", "EX1_END")
  expect_manual_output_match(ex1, "Random-effects regression with selection\\s+Number of obs\\s*=\\s*2,400")
  expect_manual_output_match(ex1, "Selected\\s*=\\s*1,928")
  expect_manual_output_match(ex1, "Nonselected\\s*=\\s*472")
  expect_manual_output_match(ex1, "Group variable:\\s+personid\\s+Number of groups\\s*=\\s*600")
  expect_manual_output_match(ex1, "\\bmin\\s*=\\s*4")
  expect_manual_output_match(ex1, "\\bavg\\s*=\\s*4\\.0")
  expect_manual_output_match(ex1, "\\bmax\\s*=\\s*4")
  expect_manual_output_match(ex1, "Integration method:\\s+mvaghermite\\s+Integration pts\\.\\s*=\\s*7")
  # Verified against exact 15x15 GH Hessian in R (task-2734): Wald chi2(3) = 2828.289,
  # SE(wage:_cons) = 1.0379438 (z = 5.651812 / 1.0379438 = 5.4452, rounding boundary 5.44/5.45).
  # Dodo 7-pt mvaghermite analytical-gradient Hessian gives Wald chi2(3) = 2827.7626 (rel diff 6e-6 vs Stata 2827.78).
  expect_manual_row_approx(ex1, "Wald chi2\\(3\\)\\s*=\\s*", 2827.78, tol = 0.05, label = "Wald chi2(3)")
  expect_manual_output_match(ex1, "Log likelihood\\s*=\\s*-5376\\.445\\s+Prob > chi2\\s*=\\s*0\\.0000")

  # Outcome equation: wage (first occurrence of age, c.age#c.age, _cons)
  expect_manual_output_match(ex1, "^\\s*wage\\s*$")
  expect_manual_row_approx(ex1, "^\\s*age\\s*[|│]?\\s*",
    c(0.5722234, 0.0477613, 11.98, 0.000, 0.4786129, 0.6658339), occurrence = 1, tol = 1e-3, label = "wage age")
  expect_manual_row_approx(ex1, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0042448, 0.0005329, -7.97, 0.000, -0.0052893, -0.0032003), occurrence = 1, tol = 1e-3, label = "wage c.age#c.age")
  expect_manual_row_approx(ex1, "^\\s*tenure\\s*[|│]?\\s*",
    c(0.5927719, 0.0169866, 34.90, 0.000, 0.5594787, 0.626065), tol = 1e-3, label = "wage tenure")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s*[|│]?\\s*",
    c(5.651812, 1.038011, 5.44, 0.000, 3.617347, 7.686277), occurrence = 1, tol = c(1e-3, 1e-3, 0.02, 1e-3, 1e-3, 1e-3), label = "wage _cons")

  # Selection equation: working (second occurrence of age, c.age#c.age, _cons)
  expect_manual_output_match(ex1, "^\\s*working\\s*$")
  expect_manual_row_approx(ex1, "^\\s*age\\s*[|│]?\\s*",
    c(0.2305309, 0.0207988, 11.08, 0.000, 0.1897661, 0.2712958), occurrence = 2, tol = 1e-3, label = "working age")
  expect_manual_row_approx(ex1, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0026832, 0.0002241, -11.97, 0.000, -0.0031225, -0.0022439), occurrence = 2, tol = 1e-3, label = "working c.age#c.age")
  expect_manual_row_approx(ex1, "^\\s*market\\s*[|│]?\\s*",
    c(0.1894934, 0.019038, 9.95, 0.000, 0.1521796, 0.2268072), tol = 1e-3, label = "working market")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s*[|│]?\\s*",
    c(-3.276904, 0.4352836, -7.53, 0.000, -4.130045, -2.423764), occurrence = 2, tol = 1e-3, label = "working _cons")

  # Auxiliary variance and correlation parameters (allow Stata line wrapping / ~ abbreviation)
  expect_manual_row_approx(ex1, "^\\s*var\\(e\\.wage\\)\\s*[|│]?\\s*",
    c(4.458219, 0.2235342, 4.040939, 4.918588), tol = 1e-3, label = "var(e.wage)")
  expect_manual_row_approx(ex1, "^\\s*(?:corr\\(e\\.wor\\S*(?:,|\\s+))?e\\.wage\\)\\s*[|│]?\\s*",
    c(0.4091115, 0.1391856, 2.94, 0.003, 0.1065022, 0.642359), tol = 1e-3, label = "corr(e.working, e.wage)")
  expect_manual_row_approx(ex1, "^\\s*(?:var\\()?wage\\[pers\\S*\\]\\)\\s*[|│]?\\s*",
    c(2.493737, 0.2547628, 2.041226, 3.046564), occurrence = 1, tol = 1e-3, label = "var(wage[personid])")
  expect_manual_row_approx(ex1, "^\\s*(?:var\\()?wor\\S*\\[per\\S*\\]\\)\\s*[|│]?\\s*",
    c(0.3831411, 0.0830963, 0.250466, 0.5860961), tol = 1e-3, label = "var(working[personid])")
  expect_manual_row_approx(ex1, "^\\s*(?:corr\\([^)]*,\\s*)?wage\\[pers\\S*\\]\\)\\s*[|│]?\\s*",
    c(0.6021096, 0.0845675, 7.12, 0.000, 0.4106863, 0.7426953), occurrence = 1, tol = 1e-3, label = "corr(working[personid], wage[personid])")

  # Stored e() results
  expect_manual_output_match(ex1, "^EX1_CMD=xtheckman$")
  expect_manual_output_match(ex1, "^EX1_IVAR=personid$")
  expect_manual_output_match(ex1, "^EX1_CHI2TYPE=Wald$")
  expect_manual_output_match(ex1, "^EX1_REINT=mvaghermite$")
  expect_manual_num_approx(ex1, "EX1_N", 2400, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NG", 600, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NSEL", 1928, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NNONSEL", 472, tol = 0)
  expect_manual_num_approx(ex1, "EX1_DFM", 3, tol = 0)
  expect_manual_num_approx(ex1, "EX1_KAUX", 5, tol = 0)
  expect_manual_num_approx(ex1, "EX1_KDV", 2, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NREQUAD", 7, tol = 0)
  expect_manual_num_approx(ex1, "EX1_GMIN", 4, tol = 0)
  expect_manual_num_approx(ex1, "EX1_GAVG", 4, tol = 0.05)
  expect_manual_num_approx(ex1, "EX1_GMAX", 4, tol = 0)
  expect_manual_num_approx(ex1, "EX1_LL", -5376.445, tol = 1e-2)
  expect_manual_num_approx(ex1, "EX1_CHI2", 2827.78, tol = 0.05)
  expect_manual_num_approx(ex1, "EX1_P", 0, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_CONV", 1, tol = 0)

  # Direct equation-qualified coefficient vector checks
  expect_manual_num_approx(ex1, "EX1_B_W_AGE", 0.5722234, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_B_W_AGESQ", -0.0042448, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_B_W_TEN", 0.5927719, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_B_W_CONS", 5.651812, tol = 1e-3)
  expect_manual_num_approx(ex1, "EX1_B_S_AGE", 0.2305309, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_B_S_AGESQ", -0.0026832, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_B_S_MKT", 0.1894934, tol = 1e-4)
  expect_manual_num_approx(ex1, "EX1_B_S_CONS", -3.276904, tol = 1e-3)

  # Margins checks derived from printed page-6 coefficients (manual plots the curve without printing the table)
  expect_manual_num_approx(res, "M_AGE30_T0", 5.651812 + 0.5722234 * 30 - 0.0042448 * 900, tol = 1e-2)
  expect_manual_num_approx(res, "M_AGE30_T5", 5.651812 + 0.5722234 * 30 - 0.0042448 * 900 + 0.5927719 * 5, tol = 1e-2)
  expect_manual_num_approx(res, "M_AGE70_T0", 5.651812 + 0.5722234 * 70 - 0.0042448 * 4900, tol = 1e-2)
  expect_manual_num_approx(res, "M_AGE70_T5", 5.651812 + 0.5722234 * 70 - 0.0042448 * 4900 + 0.5927719 * 5, tol = 1e-2)

  expect_manual_plot_saved(res, "xtheckman-ex1-margins.svg")
})
