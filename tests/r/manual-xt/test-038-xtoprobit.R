# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtoprobit
# https://www.stata.com/manuals/xtxtoprobit.pdf
#
# Worked example on tvsfpors.dta:
#   - Example 1: Random-effects ordered probit regression (xtset school,
#     xtoprobit thk prethk cc##tv)
#   - Documented options check: intmethod(ghermite) intpoints(12)

test_that("xtoprobit: Example 1 random-effects ordered probit regression and e() results", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'display "XTSET_START"',
      "xtset school",
      'display "XTSET_END"',
      'display "FIT_START"',
      "xtoprobit thk prethk cc##tv",
      'display "FIT_END"',
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_IVAR=" e(ivar)',
      'display "E_DISTRIB=" e(distrib)',
      'display "E_INTMETHOD=" e(intmethod)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_NQUAD=" e(n_quad)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_GMIN=" e(g_min)',
      'display "E_GAVG=" %10.4f e(g_avg)',
      'display "E_GMAX=" e(g_max)',
      'display "E_KCAT=" e(k_cat)',
      'display "E_KAUX=" e(k_aux)',
      'display "E_DFM=" e(df_m)',
      'display "E_LL=" %14.6f e(ll)',
      'display "E_LLC=" %14.6f e(ll_c)',
      'display "E_CHI2=" %10.4f e(chi2)',
      'display "E_P=" %10.6f e(p)',
      'display "E_CHI2C=" %10.4f e(chi2_c)',
      'display "E_SIGMAU=" %12.7f e(sigma_u)',
      'display "E_CAT_C=" colsof(e(cat))',
      'display "E_CONV=" e(converged)'
    ),
    data = c("tvsfpors")
  )

  expect_identical(res$status, 0L, info = res$output)

  xt_sec <- manual_section(res, "XTSET_START", "XTSET_END")
  expect_manual_output_match(xt_sec, "Panel\\s+variable:\\s+school\\s+\\(unbalanced\\)")

  fit_sec <- manual_section(res, "FIT_START", "FIT_END")
  expect_manual_output_match(fit_sec, "Random-effects\\s+ordered\\s+probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,600")
  expect_manual_output_match(fit_sec, "Group\\s+variable:\\s+school\\s+Number\\s+of\\s+groups\\s+=\\s+28")
  expect_manual_output_match(fit_sec, "Random\\s+effects\\s+u_i\\s+~\\s+Gaussian")
  expect_manual_output_match(fit_sec, "min\\s+=\\s+18")
  expect_manual_output_match(fit_sec, "avg\\s+=\\s+57\\.1")
  expect_manual_output_match(fit_sec, "max\\s+=\\s+137")
  expect_manual_output_match(fit_sec, "Integration\\s+method:\\s+mvaghermite\\s+Integration\\s+pts\\.\\s+=\\s+12")
  expect_manual_output_match(fit_sec, "Wald\\s+chi2\\(4\\)\\s+=\\s+128\\.05")
  expect_manual_output_match(fit_sec, "Log\\s+likelihood\\s+=\\s+-2121\\.7715\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")

  expect_manual_row_approx(fit_sec, "^\\s*prethk\\s+", c(0.2369804, 0.0227739, 10.41, 0.000, 0.1923444, 0.2816164), tol = 1e-3, label = "prethk")
  expect_manual_row_approx(fit_sec, "^\\s*1\\.cc\\s+", c(0.5490957, 0.1255108, 4.37, 0.000, 0.303099, 0.7950923), tol = 1e-3, label = "1.cc")
  expect_manual_row_approx(fit_sec, "^\\s*1\\.tv\\s+", c(0.1695405, 0.1215889, 1.39, 0.163, -0.0687693, 0.4078504), tol = 1e-3, label = "1.tv")
  expect_manual_row_approx(fit_sec, "^\\s*1\\s+1\\s+", c(-0.2951837, 0.1751969, -1.68, 0.092, -0.6385634, 0.0481959), tol = 1e-3, label = "cc#tv 1 1")
  expect_manual_row_approx(fit_sec, "^\\s*/cut1\\s+", c(-0.0682011, 0.1003374, -0.2648587, 0.1284565), tol = 1e-3, label = "/cut1")
  expect_manual_row_approx(fit_sec, "^\\s*/cut2\\s+", c(0.67681, 0.1008836, 0.4790817, 0.8745382), tol = 1e-3, label = "/cut2")
  expect_manual_row_approx(fit_sec, "^\\s*/cut3\\s+", c(1.390649, 0.1037494, 1.187304, 1.593995), tol = 1e-3, label = "/cut3")
  expect_manual_row_approx(fit_sec, "^\\s*/sigma2_u\\s+", c(0.0288527, 0.0146201, 0.0106874, 0.0778937), tol = 1e-3, label = "/sigma2_u")
  expect_manual_output_match(fit_sec, "LR\\s+test\\s+vs\\.\\s+oprobit\\s+model:\\s+chibar2\\(01\\)\\s+=\\s+11\\.98\\s+Prob\\s+>=\\s+chibar2\\s+=\\s+0\\.0003")

  # Stored e() results (Stata 19 manual pp. 6-7: e(cmd)=meglm, e(cmd2)=xtoprobit)
  expect_identical(manual_tag(res, "E_CMD"), "meglm")
  expect_identical(manual_tag(res, "E_CMD2"), "xtoprobit")
  expect_identical(manual_tag(res, "E_DEPVAR"), "thk")
  expect_identical(manual_tag(res, "E_IVAR"), "school")
  expect_identical(manual_tag(res, "E_DISTRIB"), "Gaussian")
  expect_identical(manual_tag(res, "E_INTMETHOD"), "mvaghermite")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_manual_num_approx(res, "E_NQUAD", 12, tol = 0)
  expect_manual_num_approx(res, "E_N", 1600, tol = 0)
  expect_manual_num_approx(res, "E_NG", 28, tol = 0)
  expect_manual_num_approx(res, "E_GMIN", 18, tol = 0)
  expect_manual_num_approx(res, "E_GAVG", 57.1429, tol = 0.05)
  expect_manual_num_approx(res, "E_GMAX", 137, tol = 0)
  expect_manual_num_approx(res, "E_KCAT", 4, tol = 0)
  expect_manual_num_approx(res, "E_KAUX", 4, tol = 0)
  expect_manual_num_approx(res, "E_DFM", 4, tol = 0)
  expect_manual_num_approx(res, "E_LL", -2121.7715, tol = 1e-3)
  expect_manual_num_approx(res, "E_LLC", -2127.7612, tol = 1e-3)
  expect_manual_num_approx(res, "E_CHI2", 128.05, tol = 1e-2)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_CHI2C", 11.98, tol = 1e-2)
  expect_manual_num_approx(res, "E_SIGMAU", sqrt(0.0288527), tol = 1e-3)
  expect_manual_num_approx(res, "E_CAT_C", 4, tol = 0)
  expect_manual_num_approx(res, "E_CONV", 1, tol = 0)
})

test_that("xtoprobit: documented intmethod(ghermite) option", {
  # No printed estimation table in the manual for ghermite; assert metadata
  # and convergence on tvsfpors.dta.
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      "xtset school",
      "xtoprobit thk prethk cc##tv, intmethod(ghermite) intpoints(12)",
      'display "GH_INTM=" e(intmethod)',
      'display "GH_NQUAD=" e(n_quad)',
      'display "GH_N=" e(N)',
      'display "GH_CONV=" e(converged)'
    ),
    data = c("tvsfpors")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "GH_INTM"), "ghermite")
  expect_manual_num_approx(res, "GH_NQUAD", 12, tol = 0)
  expect_manual_num_approx(res, "GH_N", 1600, tol = 0)
  expect_manual_num_approx(res, "GH_CONV", 1, tol = 0)
})
