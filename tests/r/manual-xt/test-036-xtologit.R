# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtologit
# https://www.stata.com/manuals/xtxtologit.pdf
#
# Worked example on tvsfpors.dta:
#   - Example 1: Random-effects ordered logistic regression (xtset school,
#     xtologit thk prethk cc##tv)
#   - Documented options check: replay with or (odds ratios) and
#     intmethod(ghermite) intpoints(12)

test_that("xtologit: Example 1 random-effects ordered logistic regression and e() results", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'display "XTSET_START"',
      "xtset school",
      'display "XTSET_END"',
      'display "FIT_START"',
      "xtologit thk prethk cc##tv",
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
  expect_manual_output_match(fit_sec, "Random-effects\\s+ordered\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,600")
  expect_manual_output_match(fit_sec, "Group\\s+variable:\\s+school\\s+Number\\s+of\\s+groups\\s+=\\s+28")
  expect_manual_output_match(fit_sec, "Random\\s+effects\\s+u_i\\s+~\\s+Gaussian")
  expect_manual_output_match(fit_sec, "min\\s+=\\s+18")
  expect_manual_output_match(fit_sec, "avg\\s+=\\s+57\\.1")
  expect_manual_output_match(fit_sec, "max\\s+=\\s+137")
  expect_manual_output_match(fit_sec, "Integration\\s+method:\\s+mvaghermite\\s+Integration\\s+pts\\.\\s+=\\s+12")
  expect_manual_output_match(fit_sec, "Wald\\s+chi2\\(4\\)\\s+=\\s+128\\.06")
  expect_manual_output_match(fit_sec, "Log\\s+likelihood\\s+=\\s+-2119\\.7428\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")

  expect_manual_row_approx(fit_sec, "^\\s*prethk\\s+", c(0.4032892, 0.03886, 10.38, 0.000, 0.327125, 0.4794534), tol = 1e-3, label = "prethk")
  expect_manual_row_approx(fit_sec, "^\\s*1\\.cc\\s+", c(0.9237904, 0.204074, 4.53, 0.000, 0.5238127, 1.323768), tol = 1e-3, label = "1.cc")
  expect_manual_row_approx(fit_sec, "^\\s*1\\.tv\\s+", c(0.2749937, 0.1977424, 1.39, 0.164, -0.1125744, 0.6625618), tol = 1e-3, label = "1.tv")
  expect_manual_row_approx(fit_sec, "^\\s*1\\s+1\\s+", c(-0.4659256, 0.2845963, -1.64, 0.102, -1.023724, 0.0918728), tol = 1e-3, label = "cc#tv 1 1")
  expect_manual_row_approx(fit_sec, "^\\s*/cut1\\s+", c(-0.0884493, 0.1641062, -0.4100916, 0.233193), tol = 1e-3, label = "/cut1")
  expect_manual_row_approx(fit_sec, "^\\s*/cut2\\s+", c(1.153364, 0.165616, 0.8287625, 1.477965), tol = 1e-3, label = "/cut2")
  expect_manual_row_approx(fit_sec, "^\\s*/cut3\\s+", c(2.33195, 0.1734199, 1.992053, 2.671846), tol = 1e-3, label = "/cut3")
  expect_manual_row_approx(fit_sec, "^\\s*/sigma2_u\\s+", c(0.0735112, 0.0383106, 0.0264695, 0.2041551), tol = 1e-3, label = "/sigma2_u")
  expect_manual_output_match(fit_sec, "LR\\s+test\\s+vs\\.\\s+ologit\\s+model:\\s+chibar2\\(01\\)\\s+=\\s+10\\.72\\s+Prob\\s+>=\\s+chibar2\\s+=\\s+0\\.0005")

  # Stored e() results (Stata 19 manual pp. 6-7: e(cmd)=meglm, e(cmd2)=xtologit)
  expect_identical(manual_tag(res, "E_CMD"), "meglm")
  expect_identical(manual_tag(res, "E_CMD2"), "xtologit")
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
  expect_manual_num_approx(res, "E_LL", -2119.7428, tol = 1e-3)
  expect_manual_num_approx(res, "E_LLC", -2125.1032, tol = 1e-3)
  expect_manual_num_approx(res, "E_CHI2", 128.06, tol = 1e-2)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_CHI2C", 10.72, tol = 1e-2)
  expect_manual_num_approx(res, "E_SIGMAU", sqrt(0.0735112), tol = 1e-3)
  expect_manual_num_approx(res, "E_CAT_C", 4, tol = 0)
  expect_manual_num_approx(res, "E_CONV", 1, tol = 0)
})

test_that("xtologit: documented or replay and intmethod(ghermite) options", {
  # Odds ratios exp(b) follow directly from Example 1 coefficients; ghermite
  # has no printed table in the manual so assert metadata and convergence.
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      "xtset school",
      "quietly xtologit thk prethk cc##tv",
      'display "OR_START"',
      "xtologit, or",
      'display "OR_END"',
      "xtologit thk prethk cc##tv, intmethod(ghermite) intpoints(12)",
      'display "GH_INTM=" e(intmethod)',
      'display "GH_NQUAD=" e(n_quad)',
      'display "GH_N=" e(N)',
      'display "GH_CONV=" e(converged)'
    ),
    data = c("tvsfpors")
  )

  expect_identical(res$status, 0L, info = res$output)

  or_sec <- manual_section(res, "OR_START", "OR_END")
  expect_manual_output_match(or_sec, "Odds\\s+ratio\\s+Std\\.\\s+err\\.")
  expect_manual_row_approx(or_sec, "^\\s*prethk\\s+", exp(0.4032892), tol = 1e-3, label = "prethk OR")
  expect_manual_row_approx(or_sec, "^\\s*1\\.cc\\s+", exp(0.9237904), tol = 1e-3, label = "1.cc OR")
  expect_manual_row_approx(or_sec, "^\\s*1\\.tv\\s+", exp(0.2749937), tol = 1e-3, label = "1.tv OR")
  expect_manual_row_approx(or_sec, "^\\s*1\\s+1\\s+", exp(-0.4659256), tol = 1e-3, label = "cc#tv 1 1 OR")

  expect_identical(manual_tag(res, "GH_INTM"), "ghermite")
  expect_manual_num_approx(res, "GH_NQUAD", 12, tol = 0)
  expect_manual_num_approx(res, "GH_N", 1600, tol = 0)
  expect_manual_num_approx(res, "GH_CONV", 1, tol = 0)
})
