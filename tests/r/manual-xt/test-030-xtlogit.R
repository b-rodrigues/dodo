# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtlogit
# https://www.stata.com/manuals/xtxtlogit.pdf
#
# Example 1 (union.dta, 26,200 obs, 4,434 panels):
#   use https://www.stata-press.com/data/r19/union
#   xtlogit union age grade not_smsa south##c.year
#   xtlogit union age grade not_smsa south##c.year, pa
#
# Example 2 (union.dta):
#   xtlogit union age grade not_smsa south##c.year, pa vce(robust) nolog
#   xtlogit union age grade not_smsa south##c.year, fe   // 12,035 obs, 1,690 panels

test_that("xtlogit: manual example 1 random-effects and population-averaged logit", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'display "RE_START"',
      "xtlogit union age grade not_smsa south##c.year",
      'display "RE_END"',
      'display "RE_N=" e(N)',
      'display "RE_NG=" e(N_g)',
      'display "RE_KAUX=" e(k_aux)',
      'display "RE_DFM=" e(df_m)',
      'display "RE_LL=" e(ll)',
      'display "RE_CHI2=" e(chi2)',
      'display "RE_CHI2C=" e(chi2_c)',
      'display "RE_RHO=" e(rho)',
      'display "RE_SIGMAU=" e(sigma_u)',
      'display "RE_NQUAD=" e(n_quad)',
      'display "RE_GMIN=" e(g_min)',
      'display "RE_GAVG=" e(g_avg)',
      'display "RE_GMAX=" e(g_max)',
      'display "RE_P=" e(p)',
      'display "RE_CONV=" e(converged)',
      'display "RE_CMD=" e(cmd)',
      'display "RE_MODEL=" e(model)',
      'display "RE_DEPVAR=" e(depvar)',
      'display "RE_IVAR=" e(ivar)',
      'display "RE_CHI2TYPE=" e(chi2type)',
      'display "RE_CHI2CT=" e(chi2_ct)',
      'display "RE_VCE=" e(vce)',
      'display "RE_INTM=" e(intmethod)',
      'display "RE_DISTRIB=" e(distrib)',
      'display "PA_START"',
      "xtlogit union age grade not_smsa south##c.year, pa",
      'display "PA_END"',
      'display "PA_N=" e(N)',
      'display "PA_NG=" e(N_g)',
      'display "PA_DFM=" e(df_m)',
      'display "PA_CHI2=" e(chi2)',
      'display "PA_PHI=" e(phi)',
      'display "PA_GMIN=" e(g_min)',
      'display "PA_GAVG=" e(g_avg)',
      'display "PA_GMAX=" e(g_max)',
      'display "PA_CMD=" e(cmd)',
      'display "PA_CMD2=" e(cmd2)',
      'display "PA_MODEL=" e(model)',
      'display "PA_FAMILY=" e(family)',
      'display "PA_LINK=" e(link)',
      'display "PA_CORR=" e(corr)'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)
  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # Random-effects logit
  re <- manual_section(res, "RE_START", "RE_END")
  expect_manual_output_match(re, "Random-effects logistic regression")
  expect_manual_output_match(re, "Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(re, "Group variable:\\s*idcode")
  expect_manual_output_match(re, "Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(re, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(re, "min\\s*=\\s*1")
  expect_manual_output_match(re, "avg\\s*=\\s*5\\.9")
  expect_manual_output_match(re, "max\\s*=\\s*12")
  expect_manual_output_match(re, "Integration method:\\s*mvaghermite")
  expect_manual_output_match(re, "Integration pts\\.\\s*=\\s*12")
  expect_manual_output_match(re, "Wald chi2\\(6\\)\\s*=\\s*227\\.46")
  expect_manual_output_match(re, "Log likelihood\\s*=\\s*-10540\\.274")
  expect_manual_output_match(re, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(re, "^\\s*age\\s+", c(0.0156732, 0.0149895, 1.05, 0.296, -0.0137056, 0.045052), tol = ci_tol, label = "RE age")
  expect_manual_row_approx(re, "^\\s*grade\\s+", c(0.0870851, 0.0176476, 4.93, 0.000, 0.0524965, 0.1216738), tol = ci_tol, label = "RE grade")
  expect_manual_row_approx(re, "^\\s*not_smsa\\s+", c(-0.2511884, 0.0823508, -3.05, 0.002, -0.4125929, -0.0897839), tol = ci_tol, label = "RE not_smsa")
  expect_manual_row_approx(re, "^\\s*1\\.south\\s+", c(-2.839112, 0.6413116, -4.43, 0.000, -4.096059, -1.582164), tol = ci_tol, label = "RE 1.south")
  expect_manual_row_approx(re, "^\\s*year\\s+", c(-0.0068604, 0.0156575, -0.44, 0.661, -0.0375486, 0.0238277), tol = ci_tol, label = "RE year")
  expect_manual_row_approx(re, "^\\s*1\\s+", c(0.0238506, 0.0079732, 2.99, 0.003, 0.0082235, 0.0394777), tol = ci_tol, label = "RE south#c.year")
  expect_manual_row_approx(re, "^\\s*_cons\\s+", c(-3.009365, 0.8414963, -3.58, 0.000, -4.658667, -1.360062), tol = ci_tol, label = "RE _cons")
  expect_manual_row_approx(re, "^\\s*/lnsig2u\\s+", c(1.749366, 0.0470017, 1.657245, 1.841488), tol = 1e-4, label = "RE /lnsig2u")
  expect_manual_row_approx(re, "^\\s*sigma_u\\s+", c(2.398116, 0.0563577, 2.290162, 2.511158), tol = 1e-4, label = "RE sigma_u")
  expect_manual_row_approx(re, "^\\s*rho\\s+", c(0.6361098, 0.0108797, 0.6145307, 0.6571548), tol = 1e-4, label = "RE rho")
  expect_manual_output_match(re, "LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*6004\\.43\\s+Prob >= chibar2\\s*=\\s*0\\.000")

  expect_manual_num_approx(res, "RE_N", 26200, tol = 0)
  expect_manual_num_approx(res, "RE_NG", 4434, tol = 0)
  expect_manual_num_approx(res, "RE_KAUX", 1, tol = 0)
  expect_manual_num_approx(res, "RE_DFM", 6, tol = 0)
  expect_manual_num_approx(res, "RE_LL", -10540.274, tol = 1e-3)
  expect_manual_num_approx(res, "RE_CHI2", 227.46, tol = 1e-2)
  expect_manual_num_approx(res, "RE_CHI2C", 6004.43, tol = 1e-2)
  expect_manual_num_approx(res, "RE_RHO", 0.6361098, tol = 1e-4)
  expect_manual_num_approx(res, "RE_SIGMAU", 2.398116, tol = 1e-4)
  expect_manual_num_approx(res, "RE_NQUAD", 12, tol = 0)
  expect_manual_num_approx(res, "RE_GMIN", 1, tol = 0)
  expect_manual_num_approx(res, "RE_GAVG", 5.9, tol = 0.05)
  expect_manual_num_approx(res, "RE_GMAX", 12, tol = 0)
  expect_lt(manual_num(res, "RE_P"), 1e-4)
  expect_manual_num_approx(res, "RE_CONV", 1, tol = 0)
  expect_identical(manual_tag(res, "RE_CMD"), "xtlogit")
  expect_identical(manual_tag(res, "RE_MODEL"), "re")
  expect_identical(manual_tag(res, "RE_DEPVAR"), "union")
  expect_identical(manual_tag(res, "RE_IVAR"), "idcode")
  expect_identical(manual_tag(res, "RE_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "RE_CHI2CT"), "LR")
  expect_identical(manual_tag(res, "RE_VCE"), "oim")
  expect_identical(manual_tag(res, "RE_INTM"), "mvaghermite")
  expect_identical(manual_tag(res, "RE_DISTRIB"), "Gaussian")

  # Population-averaged logit
  pa <- manual_section(res, "PA_START", "PA_END")
  expect_manual_output_match(pa, "GEE population-averaged model")
  expect_manual_output_match(pa, "Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(pa, "Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(pa, "Family:\\s*Binomial")
  expect_manual_output_match(pa, "Link:\\s*Logit")
  expect_manual_output_match(pa, "Correlation:\\s*exchangeable")
  expect_manual_output_match(pa, "Wald chi2\\(6\\)\\s*=\\s*235\\.08")
  expect_manual_output_match(pa, "Scale parameter\\s*=\\s*1")
  expect_manual_output_match(pa, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(pa, "^\\s*age\\s+", c(0.0165893, 0.0092229, 1.80, 0.072, -0.0014873, 0.0346659), tol = ci_tol, label = "PA age")
  expect_manual_row_approx(pa, "^\\s*grade\\s+", c(0.0600669, 0.0108343, 5.54, 0.000, 0.0388321, 0.0813016), tol = ci_tol, label = "PA grade")
  expect_manual_row_approx(pa, "^\\s*not_smsa\\s+", c(-0.1215445, 0.0483713, -2.51, 0.012, -0.2163505, -0.0267384), tol = ci_tol, label = "PA not_smsa")
  expect_manual_row_approx(pa, "^\\s*1\\.south\\s+", c(-1.857094, 0.372967, -4.98, 0.000, -2.588096, -1.126092), tol = ci_tol, label = "PA 1.south")
  expect_manual_row_approx(pa, "^\\s*year\\s+", c(-0.0121168, 0.0095707, -1.27, 0.205, -0.030875, 0.0066413), tol = ci_tol, label = "PA year")
  expect_manual_row_approx(pa, "^\\s*1\\s+", c(0.0160193, 0.0046076, 3.48, 0.001, 0.0069886, 0.0250501), tol = ci_tol, label = "PA south#c.year")
  expect_manual_row_approx(pa, "^\\s*_cons\\s+", c(-1.39755, 0.5089508, -2.75, 0.006, -2.395075, -0.4000247), tol = ci_tol, label = "PA _cons")

  expect_manual_num_approx(res, "PA_N", 26200, tol = 0)
  expect_manual_num_approx(res, "PA_NG", 4434, tol = 0)
  expect_manual_num_approx(res, "PA_DFM", 6, tol = 0)
  expect_manual_num_approx(res, "PA_CHI2", 235.08, tol = 1e-2)
  expect_manual_num_approx(res, "PA_PHI", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PA_GMIN", 1, tol = 0)
  expect_manual_num_approx(res, "PA_GAVG", 5.9, tol = 0.05)
  expect_manual_num_approx(res, "PA_GMAX", 12, tol = 0)
  expect_identical(manual_tag(res, "PA_CMD"), "xtgee")
  expect_identical(manual_tag(res, "PA_CMD2"), "xtlogit")
  expect_identical(manual_tag(res, "PA_MODEL"), "pa")
  expect_identical(manual_tag(res, "PA_FAMILY"), "binomial")
  expect_identical(manual_tag(res, "PA_LINK"), "logit")
  expect_identical(manual_tag(res, "PA_CORR"), "exchangeable")
})

test_that("xtlogit: manual example 2 PA robust VCE and conditional fixed-effects logit", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'display "PAR_START"',
      "xtlogit union age grade not_smsa south##c.year, pa vce(robust) nolog",
      'display "PAR_END"',
      'display "PAR_CHI2=" e(chi2)',
      'display "PAR_CMD=" e(cmd)',
      'display "PAR_CMD2=" e(cmd2)',
      'display "PAR_VCE=" e(vce)',
      'display "PAR_VCETYPE=" e(vcetype)',
      'display "FE_START"',
      "xtlogit union age grade not_smsa south##c.year, fe",
      'display "FE_END"',
      'display "FE_N=" e(N)',
      'display "FE_NG=" e(N_g)',
      'display "FE_NDROP=" e(N_drop)',
      'display "FE_NGDROP=" e(N_group_drop)',
      'display "FE_DFM=" e(df_m)',
      'display "FE_LL=" e(ll)',
      'display "FE_CHI2=" e(chi2)',
      'display "FE_GMIN=" e(g_min)',
      'display "FE_GAVG=" e(g_avg)',
      'display "FE_GMAX=" e(g_max)',
      'display "FE_P=" e(p)',
      'display "FE_CONV=" e(converged)',
      'display "FE_CMD=" e(cmd)',
      'display "FE_CMD2=" e(cmd2)',
      'display "FE_MODEL=" e(model)',
      'display "FE_CHI2TYPE=" e(chi2type)',
      'display "FE_MULT=" e(multiple)'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)
  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # PA with vce(robust) nolog
  par <- manual_section(res, "PAR_START", "PAR_END")
  expect_manual_output_match(par, "GEE population-averaged model")
  expect_manual_output_match(par, "Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(par, "Number of groups\\s*=\\s*4,434")
  expect_manual_output_match(par, "Wald chi2\\(6\\)\\s*=\\s*154\\.88")
  expect_manual_output_match(par, "Scale parameter\\s*=\\s*1")
  expect_manual_output_match(par, "Std\\. err\\. adjusted for clustering on idcode")
  expect_manual_output_match(par, "Robust")
  expect_manual_row_approx(par, "^\\s*age\\s+", c(0.0165893, 0.008951, 1.85, 0.064, -0.0009543, 0.0341329), tol = ci_tol, label = "PAR age")
  expect_manual_row_approx(par, "^\\s*grade\\s+", c(0.0600669, 0.0133193, 4.51, 0.000, 0.0339616, 0.0861722), tol = ci_tol, label = "PAR grade")
  expect_manual_row_approx(par, "^\\s*not_smsa\\s+", c(-0.1215445, 0.0613803, -1.98, 0.048, -0.2418477, -0.0012412), tol = ci_tol, label = "PAR not_smsa")
  expect_manual_row_approx(par, "^\\s*1\\.south\\s+", c(-1.857094, 0.5389238, -3.45, 0.001, -2.913366, -0.8008231), tol = ci_tol, label = "PAR 1.south")
  expect_manual_row_approx(par, "^\\s*year\\s+", c(-0.0121168, 0.0096998, -1.25, 0.212, -0.0311282, 0.0068945), tol = ci_tol, label = "PAR year")
  expect_manual_row_approx(par, "^\\s*1\\s+", c(0.0160193, 0.0067217, 2.38, 0.017, 0.002845, 0.0291937), tol = ci_tol, label = "PAR south#c.year")
  expect_manual_row_approx(par, "^\\s*_cons\\s+", c(-1.39755, 0.5603767, -2.49, 0.013, -2.495868, -0.2992317), tol = ci_tol, label = "PAR _cons")
  expect_manual_num_approx(res, "PAR_CHI2", 154.88, tol = 1e-2)
  expect_identical(manual_tag(res, "PAR_CMD"), "xtgee")
  expect_identical(manual_tag(res, "PAR_CMD2"), "xtlogit")
  expect_identical(manual_tag(res, "PAR_VCE"), "robust")
  expect_identical(manual_tag(res, "PAR_VCETYPE"), "Robust")

  # Conditional fixed-effects logit
  fe <- manual_section(res, "FE_START", "FE_END")
  expect_manual_output_match(fe, "multiple positive outcomes within groups encountered")
  expect_manual_output_match(fe, "2,744 groups \\(14,165 obs\\) omitted")
  expect_manual_output_match(fe, "Conditional fixed-effects logistic regression")
  expect_manual_output_match(fe, "Number of obs\\s*=\\s*12,035")
  expect_manual_output_match(fe, "Group variable:\\s*idcode")
  expect_manual_output_match(fe, "Number of groups\\s*=\\s*1,690")
  expect_manual_output_match(fe, "min\\s*=\\s*2")
  expect_manual_output_match(fe, "avg\\s*=\\s*7\\.1")
  expect_manual_output_match(fe, "max\\s*=\\s*12")
  expect_manual_output_match(fe, "LR chi2\\(6\\)\\s*=\\s*78\\.60")
  expect_manual_output_match(fe, "Log likelihood\\s*=\\s*-4510\\.888")
  expect_manual_output_match(fe, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_no_match(fe, "^\\s*_cons\\s+")

  expect_manual_row_approx(fe, "^\\s*age\\s+", c(0.0710973, 0.0960536, 0.74, 0.459, -0.1171643, 0.2593589), tol = ci_tol, label = "FE age")
  expect_manual_row_approx(fe, "^\\s*grade\\s+", c(0.0816111, 0.0419074, 1.95, 0.051, -0.0005259, 0.163748), tol = ci_tol, label = "FE grade")
  expect_manual_row_approx(fe, "^\\s*not_smsa\\s+", c(0.0224809, 0.1131786, 0.20, 0.843, -0.199345, 0.2443069), tol = ci_tol, label = "FE not_smsa")
  expect_manual_row_approx(fe, "^\\s*1\\.south\\s+", c(-2.856488, 0.6765694, -4.22, 0.000, -4.182539, -1.530436), tol = ci_tol, label = "FE 1.south")
  expect_manual_row_approx(fe, "^\\s*year\\s+", c(-0.0636853, 0.0967747, -0.66, 0.510, -0.2533602, 0.1259896), tol = ci_tol, label = "FE year")
  expect_manual_row_approx(fe, "^\\s*1\\s+", c(0.0264136, 0.0083216, 3.17, 0.002, 0.0101036, 0.0427235), tol = ci_tol, label = "FE south#c.year")

  expect_manual_num_approx(res, "FE_N", 12035, tol = 0)
  expect_manual_num_approx(res, "FE_NG", 1690, tol = 0)
  expect_manual_num_approx(res, "FE_NDROP", 14165, tol = 0)
  expect_manual_num_approx(res, "FE_NGDROP", 2744, tol = 0)
  expect_manual_num_approx(res, "FE_DFM", 6, tol = 0)
  expect_manual_num_approx(res, "FE_LL", -4510.888, tol = 1e-3)
  expect_manual_num_approx(res, "FE_CHI2", 78.60, tol = 1e-2)
  expect_manual_num_approx(res, "FE_GMIN", 2, tol = 0)
  expect_manual_num_approx(res, "FE_GAVG", 7.1, tol = 0.05)
  expect_manual_num_approx(res, "FE_GMAX", 12, tol = 0)
  expect_lt(manual_num(res, "FE_P"), 1e-4)
  expect_manual_num_approx(res, "FE_CONV", 1, tol = 0)
  expect_identical(manual_tag(res, "FE_CMD"), "clogit")
  expect_identical(manual_tag(res, "FE_CMD2"), "xtlogit")
  expect_identical(manual_tag(res, "FE_MODEL"), "fe")
  expect_identical(manual_tag(res, "FE_CHI2TYPE"), "LR")
  expect_identical(manual_tag(res, "FE_MULT"), "multiple")
})
