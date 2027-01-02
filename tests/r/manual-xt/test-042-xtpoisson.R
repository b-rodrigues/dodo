# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtpoisson
# https://www.stata.com/manuals/xtxtpoisson.pdf
#
# Worked examples:
#   Example 1: Random-effects (gamma and Gaussian) and conditional fixed-effects Poisson (ships)
#   Example 2: Population-averaged Poisson vs pooled clustered Poisson (ships)

test_that("xtpoisson: manual example 1 RE gamma, FE, and RE normal models", {
  res <- run_manual_example(
    c(
      'use "ships.dta", clear',
      'display "EX1_RE"',
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) irr",
      'display "EX1_RE_N=" e(N)',
      'display "EX1_RE_NG=" e(N_g)',
      'display "EX1_RE_GMIN=" e(g_min)',
      'display "EX1_RE_GAVG=" e(g_avg)',
      'display "EX1_RE_GMAX=" e(g_max)',
      'display "EX1_RE_DFM=" e(df_m)',
      'display "EX1_RE_LL=" e(ll)',
      'display "EX1_RE_LLC=" e(ll_c)',
      'display "EX1_RE_CHI2=" e(chi2)',
      'display "EX1_RE_CHI2C=" e(chi2_c)',
      'display "EX1_RE_ALPHA=" e(alpha)',
      'display "EX1_RE_CMD=" e(cmd)',
      'display "EX1_RE_MODEL=" e(model)',
      'display "EX1_RE_DISTRIB=" e(distrib)',
      'display "EX1_FE"',
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) irr fe",
      'display "EX1_FE_N=" e(N)',
      'display "EX1_FE_NG=" e(N_g)',
      'display "EX1_FE_DFM=" e(df_m)',
      'display "EX1_FE_LL=" e(ll)',
      'display "EX1_FE_CHI2=" e(chi2)',
      'display "EX1_FE_CMD=" e(cmd)',
      'display "EX1_FE_MODEL=" e(model)',
      'display "EX1_NORM"',
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) irr normal nolog",
      'display "EX1_NORM_N=" e(N)',
      'display "EX1_NORM_NG=" e(N_g)',
      'display "EX1_NORM_LL=" e(ll)',
      'display "EX1_NORM_CHI2=" e(chi2)',
      'display "EX1_NORM_CHI2C=" e(chi2_c)',
      'display "EX1_NORM_SIGMAU=" e(sigma_u)',
      'display "EX1_NORM_NQUAD=" e(n_quad)',
      'display "EX1_NORM_MODEL=" e(model)',
      'display "EX1_NORM_DISTRIB=" e(distrib)',
      'display "EX1_NORM_INTM=" e(intmethod)',
      'display "EX1_END"'
    ),
    data = "ships"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_re <- manual_section(res, "EX1_RE", "EX1_FE")
  expect_manual_output_match(sec_re, "Random-effects Poisson regression")
  expect_manual_output_match(sec_re, "Group variable:\\s*ship")
  expect_manual_output_match(sec_re, "Random effects u_i ~ Gamma")
  expect_manual_row_approx(sec_re, "Number of obs\\s*=\\s*", 34, tol = 1e-6)
  expect_manual_row_approx(sec_re, "Number of groups\\s*=\\s*", 5, tol = 1e-6)
  expect_manual_row_approx(sec_re, "\\bmin\\s*=\\s*", 6, tol = 1e-6)
  expect_manual_row_approx(sec_re, "\\bavg\\s*=\\s*", 6.8, tol = 1e-4)
  expect_manual_row_approx(sec_re, "\\bmax\\s*=\\s*", 7, tol = 1e-6)
  expect_manual_row_approx(sec_re, "Wald chi2\\(4\\)\\s*=\\s*", 50.90, tol = 1e-2)
  expect_manual_row_approx(sec_re, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec_re, "Log likelihood\\s*=\\s*", -74.811217, tol = 1e-4)
  expect_manual_output_match(sec_re, "\\bIRR\\b")
  expect_manual_row_approx(
    sec_re, "^\\s*op_75_79\\s*(?:[|│]\\s*)?",
    c(1.466305, 0.1734005, 3.24, 0.001, 1.162957, 1.848777),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*co_65_69\\s*(?:[|│]\\s*)?",
    c(2.032543, 0.304083, 4.74, 0.000, 1.515982, 2.72512),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*co_70_74\\s*(?:[|│]\\s*)?",
    c(2.356853, 0.3999259, 5.05, 0.000, 1.690033, 3.286774),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*co_75_79\\s*(?:[|│]\\s*)?",
    c(1.641913, 0.3811398, 2.14, 0.033, 1.04174, 2.58786),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(0.0013724, 0.0002992, -30.24, 0.000, 0.0008952, 0.002104),
    tol = 1e-3
  )
  expect_manual_output_match(sec_re, "ln\\(service\\)\\s*(?:[|│]\\s*)?1\\s+\\(exposure\\)")
  expect_manual_row_approx(
    sec_re, "^\\s*/lnalpha\\s*(?:[|│]\\s*)?",
    c(-2.368406, 0.8474597, -4.029397, -0.7074155),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "^\\s*alpha\\s*(?:[|│]\\s*)?",
    c(0.0936298, 0.0793475, 0.0177851, 0.4929165),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_re, "LR test of alpha=0:\\s*chibar2\\(01\\)\\s*=\\s*",
    c(10.61, 0.001),
    tol = 1e-2
  )
  expect_manual_num_approx(sec_re, "EX1_RE_N", 34, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_NG", 5, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_GMIN", 6, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_GAVG", 6.8, tol = 1e-4)
  expect_manual_num_approx(sec_re, "EX1_RE_GMAX", 7, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_DFM", 4, tol = 1e-6)
  expect_manual_num_approx(sec_re, "EX1_RE_LL", -74.811217, tol = 1e-4)
  expect_manual_num_approx(sec_re, "EX1_RE_LLC", -80.115916, tol = 1e-4)
  expect_manual_num_approx(sec_re, "EX1_RE_CHI2", 50.90, tol = 1e-2)
  expect_manual_num_approx(sec_re, "EX1_RE_CHI2C", 10.61, tol = 1e-2)
  expect_manual_num_approx(sec_re, "EX1_RE_ALPHA", 0.0936298, tol = 1e-4)
  expect_identical(manual_tag(sec_re, "EX1_RE_CMD"), "xtpoisson")
  expect_identical(manual_tag(sec_re, "EX1_RE_MODEL"), "re")
  expect_identical(manual_tag(sec_re, "EX1_RE_DISTRIB"), "Gamma")

  sec_fe <- manual_section(res, "EX1_FE", "EX1_NORM")
  expect_manual_output_match(sec_fe, "Conditional fixed-effects Poisson regression")
  expect_manual_output_match(sec_fe, "Group variable:\\s*ship")
  expect_manual_row_approx(sec_fe, "Number of obs\\s*=\\s*", 34, tol = 1e-6)
  expect_manual_row_approx(sec_fe, "Number of groups\\s*=\\s*", 5, tol = 1e-6)
  expect_manual_row_approx(sec_fe, "Wald chi2\\(4\\)\\s*=\\s*", 48.44, tol = 1e-2)
  expect_manual_row_approx(sec_fe, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec_fe, "Log likelihood\\s*=\\s*", -54.641859, tol = 1e-4)
  expect_manual_row_approx(
    sec_fe, "^\\s*op_75_79\\s*(?:[|│]\\s*)?",
    c(1.468831, 0.1737218, 3.25, 0.001, 1.164926, 1.852019),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_fe, "^\\s*co_65_69\\s*(?:[|│]\\s*)?",
    c(2.008002, 0.3004803, 4.66, 0.000, 1.497577, 2.692398),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_fe, "^\\s*co_70_74\\s*(?:[|│]\\s*)?",
    c(2.26693, 0.384865, 4.82, 0.000, 1.625274, 3.161912),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_fe, "^\\s*co_75_79\\s*(?:[|│]\\s*)?",
    c(1.573695, 0.3669393, 1.94, 0.052, 0.9964273, 2.485397),
    tol = 1e-3
  )
  expect_manual_output_match(sec_fe, "ln\\(service\\)\\s*(?:[|│]\\s*)?1\\s+\\(exposure\\)")
  expect_manual_num_approx(sec_fe, "EX1_FE_N", 34, tol = 1e-6)
  expect_manual_num_approx(sec_fe, "EX1_FE_NG", 5, tol = 1e-6)
  expect_manual_num_approx(sec_fe, "EX1_FE_DFM", 4, tol = 1e-6)
  expect_manual_num_approx(sec_fe, "EX1_FE_LL", -54.641859, tol = 1e-4)
  expect_manual_num_approx(sec_fe, "EX1_FE_CHI2", 48.44, tol = 1e-2)
  expect_identical(manual_tag(sec_fe, "EX1_FE_CMD"), "xtpoisson")
  expect_identical(manual_tag(sec_fe, "EX1_FE_MODEL"), "fe")

  sec_norm <- manual_section(res, "EX1_NORM", "EX1_END")
  expect_manual_output_match(sec_norm, "Random-effects Poisson regression")
  expect_manual_output_match(sec_norm, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(sec_norm, "Integration method:\\s*mvaghermite")
  expect_manual_row_approx(sec_norm, "Integration pts\\.\\s*=\\s*", 12, tol = 1e-6)
  expect_manual_row_approx(sec_norm, "Wald chi2\\(4\\)\\s*=\\s*", 50.95, tol = 1e-2)
  expect_manual_row_approx(sec_norm, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(sec_norm, "Log likelihood\\s*=\\s*", -74.780982, tol = 1e-4)
  expect_manual_row_approx(
    sec_norm, "^\\s*op_75_79\\s*(?:[|│]\\s*)?",
    c(1.466677, 0.1734403, 3.24, 0.001, 1.163259, 1.849236),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "^\\s*co_65_69\\s*(?:[|│]\\s*)?",
    c(2.032604, 0.3040933, 4.74, 0.000, 1.516025, 2.725205),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "^\\s*co_70_74\\s*(?:[|│]\\s*)?",
    c(2.357045, 0.3998397, 5.05, 0.000, 1.690338, 3.286717),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "^\\s*co_75_79\\s*(?:[|│]\\s*)?",
    c(1.646935, 0.3820235, 2.15, 0.031, 1.045278, 2.594905),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(0.0013075, 0.0002775, -31.28, 0.000, 0.0008625, 0.001982),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "^\\s*/lnsig2u\\s*(?:[|│]\\s*)?",
    c(-2.351868, 0.8586262, -4.034745, -0.6689918),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "^\\s*sigma_u\\s*(?:[|│]\\s*)?",
    c(0.3085306, 0.1324562, 0.1330045, 0.7156988),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_norm, "LR test of sigma_u=0:\\s*chibar2\\(01\\)\\s*=\\s*",
    c(10.67, 0.001),
    tol = 1e-2
  )
  expect_manual_num_approx(sec_norm, "EX1_NORM_N", 34, tol = 1e-6)
  expect_manual_num_approx(sec_norm, "EX1_NORM_NG", 5, tol = 1e-6)
  expect_manual_num_approx(sec_norm, "EX1_NORM_LL", -74.780982, tol = 1e-4)
  expect_manual_num_approx(sec_norm, "EX1_NORM_CHI2", 50.95, tol = 1e-2)
  expect_manual_num_approx(sec_norm, "EX1_NORM_CHI2C", 10.67, tol = 1e-2)
  expect_manual_num_approx(sec_norm, "EX1_NORM_SIGMAU", 0.3085306, tol = 1e-4)
  expect_manual_num_approx(sec_norm, "EX1_NORM_NQUAD", 12, tol = 1e-6)
  expect_identical(manual_tag(sec_norm, "EX1_NORM_MODEL"), "re")
  expect_identical(manual_tag(sec_norm, "EX1_NORM_DISTRIB"), "Gaussian")
  expect_identical(manual_tag(sec_norm, "EX1_NORM_INTM"), "mvaghermite")
})

test_that("xtpoisson: manual example 2 population-averaged vs pooled clustered Poisson", {
  res <- run_manual_example(
    c(
      'use "ships.dta", clear',
      'display "EX2_PA"',
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) pa vce(robust) eform",
      'display "EX2_PA_N=" e(N)',
      'display "EX2_PA_NG=" e(N_g)',
      'display "EX2_PA_CHI2=" e(chi2)',
      'display "EX2_PA_CMD=" e(cmd)',
      'display "EX2_PA_CMD2=" e(cmd2)',
      'display "EX2_PA_MODEL=" e(model)',
      'display "EX2_PA_FAM=" e(family)',
      'display "EX2_PA_LINK=" e(link)',
      'display "EX2_PA_CORR=" e(corr)',
      'display "EX2_POOL"',
      "poisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) vce(cluster ship) irr",
      'display "EX2_POOL_N=" e(N)',
      'display "EX2_POOL_LL=" e(ll)',
      'display "EX2_POOL_R2P=" e(r2_p)',
      'display "EX2_END"'
    ),
    data = "ships"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_pa <- manual_section(res, "EX2_PA", "EX2_POOL")
  expect_manual_output_match(sec_pa, "GEE population-averaged model")
  expect_manual_output_match(sec_pa, "Group variable:\\s*ship")
  expect_manual_output_match(sec_pa, "Family:\\s*Poisson")
  expect_manual_output_match(sec_pa, "Link:\\s*Log")
  expect_manual_output_match(sec_pa, "Correlation:\\s*exchangeable")
  expect_manual_output_match(sec_pa, "Scale parameter\\s*=\\s*1")
  expect_manual_row_approx(sec_pa, "Number of obs\\s*=\\s*", 34, tol = 1e-6)
  expect_manual_row_approx(sec_pa, "Number of groups\\s*=\\s*", 5, tol = 1e-6)
  expect_manual_row_approx(sec_pa, "\\bmin\\s*=\\s*", 6, tol = 1e-6)
  expect_manual_row_approx(sec_pa, "\\bavg\\s*=\\s*", 6.8, tol = 1e-4)
  expect_manual_row_approx(sec_pa, "\\bmax\\s*=\\s*", 7, tol = 1e-6)
  expect_manual_row_approx(sec_pa, "Wald chi2\\(4\\)\\s*=\\s*", 252.94, tol = 1e-2)
  expect_manual_row_approx(sec_pa, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_output_match(sec_pa, "Std\\. err\\. adjusted for clustering on ship")
  expect_manual_row_approx(
    sec_pa, "^\\s*op_75_79\\s*(?:[|│]\\s*)?",
    c(1.483299, 0.1197901, 4.88, 0.000, 1.266153, 1.737685),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*co_65_69\\s*(?:[|│]\\s*)?",
    c(2.038477, 0.1809524, 8.02, 0.000, 1.712955, 2.425859),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*co_70_74\\s*(?:[|│]\\s*)?",
    c(2.643467, 0.4093947, 6.28, 0.000, 1.951407, 3.580962),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*co_75_79\\s*(?:[|│]\\s*)?",
    c(1.876656, 0.33075, 3.57, 0.000, 1.328511, 2.650966),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pa, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(0.0010255, 0.0000721, -97.90, 0.000, 0.0008935, 0.001177),
    tol = 1e-3
  )
  expect_manual_output_match(sec_pa, "ln\\(service\\)\\s*(?:[|│]\\s*)?1\\s+\\(exposure\\)")
  expect_manual_num_approx(sec_pa, "EX2_PA_N", 34, tol = 1e-6)
  expect_manual_num_approx(sec_pa, "EX2_PA_NG", 5, tol = 1e-6)
  expect_manual_num_approx(sec_pa, "EX2_PA_CHI2", 252.94, tol = 1e-2)
  expect_identical(manual_tag(sec_pa, "EX2_PA_CMD"), "xtgee")
  expect_identical(manual_tag(sec_pa, "EX2_PA_CMD2"), "xtpoisson")
  expect_identical(manual_tag(sec_pa, "EX2_PA_MODEL"), "pa")
  expect_identical(manual_tag(sec_pa, "EX2_PA_FAM"), "Poisson")
  expect_identical(manual_tag(sec_pa, "EX2_PA_LINK"), "log")
  expect_identical(manual_tag(sec_pa, "EX2_PA_CORR"), "exchangeable")

  sec_pool <- manual_section(res, "EX2_POOL", "EX2_END")
  expect_manual_output_match(sec_pool, "Poisson regression")
  expect_manual_row_approx(sec_pool, "Number of obs\\s*=\\s*", 34, tol = 1e-6)
  expect_manual_output_match(sec_pool, "Wald chi2\\(3\\)\\s*=\\s*\\.")
  expect_manual_output_match(sec_pool, "Prob > chi2\\s*=\\s*\\.")
  expect_manual_row_approx(sec_pool, "Pseudo R2\\s*=\\s*", 0.3438, tol = 1e-4)
  expect_manual_row_approx(sec_pool, "Log pseudolikelihood\\s*=\\s*", -80.115916, tol = 1e-4)
  expect_manual_output_match(sec_pool, "Std\\. err\\. adjusted for 5 clusters in ship")
  expect_manual_row_approx(
    sec_pool, "^\\s*op_75_79\\s*(?:[|│]\\s*)?",
    c(1.47324, 0.1287036, 4.44, 0.000, 1.2414, 1.748377),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pool, "^\\s*co_65_69\\s*(?:[|│]\\s*)?",
    c(2.125914, 0.2850531, 5.62, 0.000, 1.634603, 2.764897),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pool, "^\\s*co_70_74\\s*(?:[|│]\\s*)?",
    c(2.860138, 0.6213563, 4.84, 0.000, 1.868384, 4.378325),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pool, "^\\s*co_75_79\\s*(?:[|│]\\s*)?",
    c(2.021926, 0.4265285, 3.34, 0.001, 1.337221, 3.057227),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_pool, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(0.0009609, 0.0000277, -240.66, 0.000, 0.000908, 0.0010168),
    tol = 1e-3
  )
  expect_manual_num_approx(sec_pool, "EX2_POOL_N", 34, tol = 1e-6)
  expect_manual_num_approx(sec_pool, "EX2_POOL_LL", -80.115916, tol = 1e-4)
  expect_manual_num_approx(sec_pool, "EX2_POOL_R2P", 0.3438, tol = 1e-4)
})
