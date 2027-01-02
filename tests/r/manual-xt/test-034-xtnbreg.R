# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtnbreg
# https://www.stata.com/manuals/xtxtnbreg.pdf
#
# Worked examples on airacc.dta (panel variable airline is pre-xtset):
#   - Example 1: Random-effects and conditional fixed-effects negative binomial
#     models with exposure(pmiles) and irr
#   - Example 2: Population-averaged negative binomial model (pa vce(robust) irr)
#     compared with pooled nbreg with vce(cluster airline)

test_that("xtnbreg: Example 1 RE and FE negative binomial models with exposure and irr", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      'display "RE_START"',
      "xtnbreg i_cnt inprog, exposure(pmiles) irr",
      'display "RE_END"',
      'display "RE_CMD=" e(cmd)',
      'display "RE_MODEL=" e(model)',
      'display "RE_DISTRIB=" e(distrib)',
      'display "RE_DEPVAR=" e(depvar)',
      'display "RE_IVAR=" e(ivar)',
      'display "RE_OFFSET=" e(offset)',
      'display "RE_CHI2TYPE=" e(chi2type)',
      'display "RE_N=" e(N)',
      'display "RE_NG=" e(N_g)',
      'display "RE_GMIN=" e(g_min)',
      'display "RE_GAVG=" %10.4f e(g_avg)',
      'display "RE_GMAX=" e(g_max)',
      'display "RE_DFM=" e(df_m)',
      'display "RE_KAUX=" e(k_aux)',
      'display "RE_LL=" %14.6f e(ll)',
      'display "RE_CHI2=" %10.4f e(chi2)',
      'display "RE_P=" %10.6f e(p)',
      'display "RE_CHI2C=" %10.4f e(chi2_c)',
      'display "RE_R=" %14.6f e(r)',
      'display "RE_S=" %14.6f e(s)',
      'display "RE_CONV=" e(converged)',
      'display "FE_START"',
      "xtnbreg i_cnt inprog, exposure(pmiles) irr fe nolog",
      'display "FE_END"',
      'display "FE_CMD=" e(cmd)',
      'display "FE_MODEL=" e(model)',
      'display "FE_DEPVAR=" e(depvar)',
      'display "FE_IVAR=" e(ivar)',
      'display "FE_OFFSET=" e(offset)',
      'display "FE_N=" e(N)',
      'display "FE_NG=" e(N_g)',
      'display "FE_DFM=" e(df_m)',
      'display "FE_LL=" %14.6f e(ll)',
      'display "FE_CHI2=" %10.4f e(chi2)',
      'display "FE_P=" %10.6f e(p)',
      'display "FE_CONV=" e(converged)'
    ),
    data = c("airacc")
  )

  expect_identical(res$status, 0L, info = res$output)

  # RE model
  re_sec <- manual_section(res, "RE_START", "RE_END")
  expect_manual_output_match(re_sec, "Random-effects\\s+negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(re_sec, "Group\\s+variable:\\s+airline\\s+Number\\s+of\\s+groups\\s+=\\s+20")
  expect_manual_output_match(re_sec, "Random\\s+effects\\s+u_i\\s+~\\s+Beta")
  expect_manual_output_match(re_sec, "min\\s+=\\s+4")
  expect_manual_output_match(re_sec, "avg\\s+=\\s+4\\.0")
  expect_manual_output_match(re_sec, "max\\s+=\\s+4")
  expect_manual_output_match(re_sec, "Wald\\s+chi2\\(1\\)\\s+=\\s+2\\.04")
  expect_manual_output_match(re_sec, "Log\\s+likelihood\\s+=\\s+-265\\.38202\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.1532")
  expect_manual_row_approx(re_sec, "^\\s*inprog\\s+", c(0.911673, 0.0590277, -1.43, 0.153, 0.8030206, 1.035027), tol = 1e-3, label = "RE inprog IRR")
  expect_manual_row_approx(re_sec, "^\\s*_cons\\s+", c(0.0367524, 0.0407032, -2.98, 0.003, 0.0041936, 0.3220983), tol = 1e-3, label = "RE _cons IRR")
  expect_manual_output_match(re_sec, "ln\\(pmiles\\)\\s*(?:[|│]\\s*)?1\\s+\\(exposure\\)")
  expect_manual_row_approx(re_sec, "^\\s*/ln_r\\s+", c(4.794991, 0.951781, 2.929535, 6.660448), tol = 1e-3, label = "RE /ln_r")
  expect_manual_row_approx(re_sec, "^\\s*/ln_s\\s+", c(3.268052, 0.4709033, 2.345098, 4.191005), tol = 1e-3, label = "RE /ln_s")
  expect_manual_row_approx(re_sec, "^\\s*r\\s+", c(120.9033, 115.0735, 18.71892, 780.9007), tol = 1e-2, label = "RE r")
  expect_manual_row_approx(re_sec, "^\\s*s\\s+", c(26.26013, 12.36598, 10.4343, 66.08918), tol = 1e-2, label = "RE s")
  expect_manual_output_match(re_sec, "LR\\s+test\\s+vs\\.\\s+pooled:\\s+chibar2\\(01\\)\\s+=\\s+19\\.03\\s+Prob\\s+>=\\s+chibar2\\s+=\\s+0\\.000")

  expect_identical(manual_tag(res, "RE_CMD"), "xtnbreg")
  expect_identical(manual_tag(res, "RE_MODEL"), "re")
  expect_identical(manual_tag(res, "RE_DISTRIB"), "Beta")
  expect_identical(manual_tag(res, "RE_DEPVAR"), "i_cnt")
  expect_identical(manual_tag(res, "RE_IVAR"), "airline")
  expect_identical(manual_tag(res, "RE_OFFSET"), "ln(pmiles)")
  expect_identical(manual_tag(res, "RE_CHI2TYPE"), "Wald")
  expect_manual_num_approx(res, "RE_N", 80, tol = 0)
  expect_manual_num_approx(res, "RE_NG", 20, tol = 0)
  expect_manual_num_approx(res, "RE_GMIN", 4, tol = 0)
  expect_manual_num_approx(res, "RE_GAVG", 4, tol = 0)
  expect_manual_num_approx(res, "RE_GMAX", 4, tol = 0)
  expect_manual_num_approx(res, "RE_DFM", 1, tol = 0)
  expect_manual_num_approx(res, "RE_KAUX", 2, tol = 0)
  expect_manual_num_approx(res, "RE_LL", -265.38202, tol = 1e-3)
  expect_manual_num_approx(res, "RE_CHI2", 2.04, tol = 1e-2)
  expect_manual_num_approx(res, "RE_P", 0.1532, tol = 1e-3)
  expect_manual_num_approx(res, "RE_CHI2C", 19.03, tol = 1e-2)
  expect_manual_num_approx(res, "RE_R", 120.9033, tol = 1e-2)
  expect_manual_num_approx(res, "RE_S", 26.26013, tol = 1e-2)
  expect_manual_num_approx(res, "RE_CONV", 1, tol = 0)

  # FE model (note: manual p. 8 prints Wald chi2(1) = 2.11, whereas the Stored
  # results table on p. 11 labels e(chi2type) as LR; assert the printed header).
  fe_sec <- manual_section(res, "FE_START", "FE_END")
  expect_manual_output_match(fe_sec, "Conditional\\s+FE\\s+negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(fe_sec, "Group\\s+variable:\\s+airline\\s+Number\\s+of\\s+groups\\s+=\\s+20")
  expect_manual_output_match(fe_sec, "Wald\\s+chi2\\(1\\)\\s+=\\s+2\\.11")
  expect_manual_output_match(fe_sec, "Log\\s+likelihood\\s+=\\s+-174\\.25143\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.1463")
  expect_manual_row_approx(fe_sec, "^\\s*inprog\\s+", c(0.9062669, 0.0613917, -1.45, 0.146, 0.793587, 1.034946), tol = 1e-3, label = "FE inprog IRR")
  expect_manual_row_approx(fe_sec, "^\\s*_cons\\s+", c(0.0329025, 0.0331262, -3.39, 0.001, 0.0045734, 0.2367111), tol = 1e-3, label = "FE _cons IRR")
  expect_manual_output_match(fe_sec, "ln\\(pmiles\\)\\s*(?:[|│]\\s*)?1\\s+\\(exposure\\)")

  expect_identical(manual_tag(res, "FE_CMD"), "xtnbreg")
  expect_identical(manual_tag(res, "FE_MODEL"), "fe")
  expect_identical(manual_tag(res, "FE_DEPVAR"), "i_cnt")
  expect_identical(manual_tag(res, "FE_IVAR"), "airline")
  expect_identical(manual_tag(res, "FE_OFFSET"), "ln(pmiles)")
  expect_manual_num_approx(res, "FE_N", 80, tol = 0)
  expect_manual_num_approx(res, "FE_NG", 20, tol = 0)
  expect_manual_num_approx(res, "FE_DFM", 1, tol = 0)
  expect_manual_num_approx(res, "FE_LL", -174.25143, tol = 1e-3)
  expect_manual_num_approx(res, "FE_CHI2", 2.11, tol = 1e-2)
  expect_manual_num_approx(res, "FE_P", 0.1463, tol = 1e-3)
  expect_manual_num_approx(res, "FE_CONV", 1, tol = 0)
})

test_that("xtnbreg: Example 2 PA model with robust SEs vs pooled nbreg clustered", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      'display "PA_START"',
      "xtnbreg i_cnt inprog, exposure(pmiles) irr vce(robust) pa",
      'display "PA_END"',
      'display "PA_CMD=" e(cmd)',
      'display "PA_CMD2=" e(cmd2)',
      'display "PA_MODEL=" e(model)',
      'display "PA_LINK=" e(link)',
      'display "PA_CORR=" e(corr)',
      'display "PA_VCE=" e(vce)',
      'display "PA_VCETYPE=" e(vcetype)',
      'display "PA_CHI2TYPE=" e(chi2type)',
      'display "PA_DEPVAR=" e(depvar)',
      'display "PA_IVAR=" e(ivar)',
      'display "PA_OFFSET=" e(offset)',
      'display "PA_N=" e(N)',
      'display "PA_NG=" e(N_g)',
      'display "PA_DFM=" e(df_m)',
      'display "PA_CHI2=" %10.4f e(chi2)',
      'display "PA_P=" %10.6f e(p)',
      'display "PA_PHI=" %10.4f e(phi)',
      'display "NB_START"',
      "nbreg i_cnt inprog, exposure(pmiles) irr vce(cluster airline)",
      'display "NB_END"',
      'display "NB_CMD=" e(cmd)',
      'display "NB_N=" e(N)',
      'display "NB_NCLUST=" e(N_clust)',
      'display "NB_CLUSTVAR=" e(clustvar)',
      'display "NB_LL=" %14.6f e(ll)',
      'display "NB_CHI2=" %10.4f e(chi2)',
      'display "NB_P=" %10.6f e(p)',
      'display "NB_R2P=" %10.6f e(r2_p)',
      'display "NB_ALPHA=" %12.7f e(alpha)'
    ),
    data = c("airacc")
  )

  expect_identical(res$status, 0L, info = res$output)

  # PA model
  pa_sec <- manual_section(res, "PA_START", "PA_END")
  expect_manual_output_match(pa_sec, "GEE\\s+population-averaged\\s+model\\s+Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(pa_sec, "Group\\s+variable:\\s+airline\\s+Number\\s+of\\s+groups\\s+=\\s+20")
  expect_manual_output_match(pa_sec, "Family:\\s+Negative\\s+binomial\\(k=1\\)")
  expect_manual_output_match(pa_sec, "Link:\\s+Log")
  expect_manual_output_match(pa_sec, "Correlation:\\s+exchangeable")
  expect_manual_output_match(pa_sec, "Wald\\s+chi2\\(1\\)\\s+=\\s+1\\.28")
  expect_manual_output_match(pa_sec, "Scale\\s+parameter\\s+=\\s+1\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.2571")
  expect_manual_output_match(pa_sec, "adjusted\\s+for\\s+clustering\\s+on\\s+airline")
  expect_manual_output_match(pa_sec, "\\bSemirobust\\b")
  expect_manual_row_approx(pa_sec, "^\\s*inprog\\s+", c(0.927275, 0.0617857, -1.13, 0.257, 0.8137513, 1.056636), tol = 1e-3, label = "PA inprog IRR")
  expect_manual_row_approx(pa_sec, "^\\s*_cons\\s+", c(0.0080211, 0.0004117, -94.02, 0.000, 0.0072535, 0.00887), tol = 1e-3, label = "PA _cons IRR")
  expect_manual_output_match(pa_sec, "ln\\(pmiles\\)\\s*(?:[|│]\\s*)?1\\s+\\(exposure\\)")

  # Stored e() results (Stata 19 manual pp. 12-13: e(cmd)=xtgee, e(cmd2)=xtnbreg)
  expect_identical(manual_tag(res, "PA_CMD"), "xtgee")
  expect_identical(manual_tag(res, "PA_CMD2"), "xtnbreg")
  expect_identical(manual_tag(res, "PA_MODEL"), "pa")
  expect_identical(manual_tag(res, "PA_LINK"), "log")
  expect_identical(manual_tag(res, "PA_CORR"), "exchangeable")
  expect_identical(manual_tag(res, "PA_VCE"), "robust")
  expect_identical(manual_tag(res, "PA_VCETYPE"), "Semirobust")
  expect_identical(manual_tag(res, "PA_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "PA_DEPVAR"), "i_cnt")
  expect_identical(manual_tag(res, "PA_IVAR"), "airline")
  expect_identical(manual_tag(res, "PA_OFFSET"), "ln(pmiles)")
  expect_manual_num_approx(res, "PA_N", 80, tol = 0)
  expect_manual_num_approx(res, "PA_NG", 20, tol = 0)
  expect_manual_num_approx(res, "PA_DFM", 1, tol = 0)
  expect_manual_num_approx(res, "PA_CHI2", 1.28, tol = 1e-2)
  expect_manual_num_approx(res, "PA_P", 0.2571, tol = 1e-3)
  expect_manual_num_approx(res, "PA_PHI", 1, tol = 1e-4)

  # Pooled nbreg comparison
  nb_sec <- manual_section(res, "NB_START", "NB_END")
  expect_manual_output_match(nb_sec, "Negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(nb_sec, "Wald\\s+chi2\\(1\\)\\s+=\\s+0\\.60")
  expect_manual_output_match(nb_sec, "Dispersion:\\s+mean\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.4369")
  expect_manual_output_match(nb_sec, "Log\\s+pseudolikelihood\\s+=\\s+-274\\.55077\\s+Pseudo\\s+R2\\s+=\\s+0\\.0009")
  expect_manual_output_match(nb_sec, "adjusted\\s+for\\s+20\\s+clusters\\s+in\\s+airline")
  expect_manual_row_approx(nb_sec, "^\\s*inprog\\s+", c(0.9429015, 0.0713091, -0.78, 0.437, 0.8130032, 1.093555), tol = 1e-3, label = "nbreg inprog IRR")
  expect_manual_row_approx(nb_sec, "^\\s*_cons\\s+", c(0.007956, 0.0004237, -90.77, 0.000, 0.0071674, 0.0088314), tol = 1e-3, label = "nbreg _cons IRR")
  expect_manual_output_match(nb_sec, "ln\\(pmiles\\)\\s+1\\s+\\(exposure\\)")
  expect_manual_row_approx(nb_sec, "^\\s*/lnalpha\\s+", c(-2.835089, 0.3351784, -3.492027, -2.178151), tol = 1e-3, label = "nbreg /lnalpha")
  expect_manual_row_approx(nb_sec, "^\\s*alpha\\s+", c(0.0587133, 0.0196794, 0.0304391, 0.1132507), tol = 1e-3, label = "nbreg alpha")

  expect_identical(manual_tag(res, "NB_CMD"), "nbreg")
  expect_manual_num_approx(res, "NB_N", 80, tol = 0)
  expect_manual_num_approx(res, "NB_NCLUST", 20, tol = 0)
  expect_identical(manual_tag(res, "NB_CLUSTVAR"), "airline")
  expect_manual_num_approx(res, "NB_LL", -274.55077, tol = 1e-3)
  expect_manual_num_approx(res, "NB_CHI2", 0.60, tol = 1e-2)
  expect_manual_num_approx(res, "NB_P", 0.4369, tol = 1e-3)
  expect_manual_num_approx(res, "NB_R2P", 0.0009, tol = 1e-4)
  expect_manual_num_approx(res, "NB_ALPHA", 0.0587133, tol = 1e-3)
})
