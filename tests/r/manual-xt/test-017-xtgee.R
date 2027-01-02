# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtgee
# https://www.stata.com/manuals/xtxtgee.pdf
#
# Population-averaged panel-data models via generalized estimating equations.
# Example 1: nlswork2.dta — `regress ln_w grade age c.age#c.age` vs
#   `xtgee ln_w grade age c.age#c.age, corr(indep) nmp`.
# Example 2: nlswork2.dta — `xtgee ..., nolog` (default Gaussian/identity/
#   exchangeable), `xtreg ..., mle`, `xtreg ..., re`, and
#   `xtgee ..., vce(robust) nolog`.

test_that("xtgee: manual example 1 (regress vs xtgee, corr(indep) nmp)", {
  res <- run_manual_example(
    c(
      'use "nlswork2.dta", clear',
      'display "EX1_REG_START"',
      "regress ln_w grade age c.age#c.age",
      'display "EX1_REG_END"',
      'display "EX1_GEE_START"',
      "xtgee ln_w grade age c.age#c.age, corr(indep) nmp",
      'display "EX1_GEE_CMD=" e(cmd)',
      'display "EX1_GEE_MODEL=" e(model)',
      'display "EX1_GEE_FAMILY=" e(family)',
      'display "EX1_GEE_LINK=" e(link)',
      'display "EX1_GEE_CORR=" e(corr)',
      'display "EX1_GEE_NMP=" e(nmp)',
      'display "EX1_GEE_IVAR=" e(ivar)',
      'display "EX1_GEE_CHI2TYPE=" e(chi2type)',
      'display "EX1_GEE_N=" e(N)',
      'display "EX1_GEE_NG=" e(N_g)',
      'display "EX1_GEE_DFM=" e(df_m)',
      'display "EX1_GEE_CHI2=" e(chi2)',
      'display "EX1_GEE_P=" e(p)',
      'display "EX1_GEE_PHI=" e(phi)',
      'display "EX1_GEE_DFPEAR=" e(df_pear)',
      'display "EX1_GEE_DEV=" e(deviance)',
      'display "EX1_GEE_DISPERS=" e(dispers)',
      'display "EX1_GEE_GMIN=" e(g_min)',
      'display "EX1_GEE_GAVG=" e(g_avg)',
      'display "EX1_GEE_GMAX=" e(g_max)',
      'display "EX1_GEE_END"'
    ),
    data = "nlswork2"
  )

  expect_identical(res$status, 0L, info = res$output)

  reg <- manual_section(res, "EX1_REG_START", "EX1_REG_END")
  expect_manual_output_match(reg, "Number of obs\\s*=\\s*16,085")
  expect_manual_output_match(reg, "F\\(3,\\s*16081\\)\\s*=\\s*1413\\.68")
  expect_manual_output_match(reg, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(reg, "R-squared\\s*=\\s*0\\.2087")
  expect_manual_output_match(reg, "Adj R-squared\\s*=\\s*0\\.2085")
  expect_manual_output_match(reg, "Root MSE\\s*=\\s*\\.37536")
  expect_manual_row_approx(reg, "^\\s*Model\\s*[|│]?\\s*",
    c(597.54468, 3, 199.18156), tol = 1e-2, label = "reg Model SS/df/MS")
  expect_manual_row_approx(reg, "^\\s*Residual\\s*[|│]?\\s*",
    c(2265.74584, 16081, 0.14089583), tol = 1e-2, label = "reg Residual SS/df/MS")
  expect_manual_row_approx(reg, "^\\s*Total\\s*[|│]?\\s*",
    c(2863.29052, 16084, 0.178021047), tol = 1e-2, label = "reg Total SS/df/MS")
  expect_manual_row_approx(reg, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0724483, 0.0014229, 50.91, 0.000, 0.0696592, 0.0752374), tol = 1e-3, label = "reg grade")
  expect_manual_row_approx(reg, "^\\s*age\\s*[|│]?\\s*",
    c(0.1064874, 0.0083644, 12.73, 0.000, 0.0900922, 0.1228825), tol = 1e-3, label = "reg age")
  expect_manual_row_approx(reg, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0016931, 0.0001655, -10.23, 0.000, -0.0020174, -0.0013688), tol = 1e-3, label = "reg c.age#c.age")
  expect_manual_row_approx(reg, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.8681487, 0.1024896, -8.47, 0.000, -1.06904, -0.6672577), tol = 1e-3, label = "reg _cons")

  gee <- manual_section(res, "EX1_GEE_START", "EX1_GEE_END")
  expect_manual_output_match(gee, "Iteration 1:\\s+Tolerance\\s*=")
  expect_manual_output_match(gee, "GEE population-averaged model\\s+Number of obs\\s*=\\s*16,085")
  expect_manual_output_match(gee, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*3,913")
  expect_manual_output_match(gee, "Family:\\s+Gaussian")
  expect_manual_output_match(gee, "Link:\\s+Identity\\s+min\\s*=\\s*1")
  expect_manual_output_match(gee, "Correlation:\\s+independent\\s+avg\\s*=\\s*4\\.1")
  expect_manual_output_match(gee, "\\bmax\\s*=\\s*9")
  expect_manual_output_match(gee, "Wald chi2\\(3\\)\\s*=\\s*4241\\.04")
  expect_manual_output_match(gee, "Scale parameter\\s*=\\s*\\.1408958\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(gee, "Pearson chi2\\(16081\\)\\s*=\\s*2265\\.75\\s+Deviance\\s*=\\s*2265\\.75")
  expect_manual_output_match(gee, "Dispersion \\(Pearson\\)\\s*=\\s*\\.1408958\\s+Dispersion\\s*=\\s*\\.1408958")

  expect_manual_row_approx(gee, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0724483, 0.0014229, 50.91, 0.000, 0.0696594, 0.0752372), tol = 1e-3, label = "gee indep grade")
  expect_manual_row_approx(gee, "^\\s*age\\s*[|│]?\\s*",
    c(0.1064874, 0.0083644, 12.73, 0.000, 0.0900935, 0.1228812), tol = 1e-3, label = "gee indep age")
  expect_manual_row_approx(gee, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0016931, 0.0001655, -10.23, 0.000, -0.0020174, -0.0013688), tol = 1e-3, label = "gee indep c.age#c.age")
  expect_manual_row_approx(gee, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.8681487, 0.1024896, -8.47, 0.000, -1.069025, -0.6672728), tol = 1e-3, label = "gee indep _cons")

  expect_manual_output_match(gee, "^EX1_GEE_CMD=xtgee$")
  expect_manual_output_match(gee, "^EX1_GEE_MODEL=pa$")
  expect_manual_output_match(gee, "^EX1_GEE_FAMILY=gaussian$")
  expect_manual_output_match(gee, "^EX1_GEE_LINK=identity$")
  expect_manual_output_match(gee, "^EX1_GEE_CORR=independent$")
  expect_manual_output_match(gee, "^EX1_GEE_NMP=nmp$")
  expect_manual_output_match(gee, "^EX1_GEE_IVAR=idcode$")
  expect_manual_output_match(gee, "^EX1_GEE_CHI2TYPE=Wald$")
  expect_manual_num_approx(gee, "EX1_GEE_N", 16085, tol = 0)
  expect_manual_num_approx(gee, "EX1_GEE_NG", 3913, tol = 0)
  expect_manual_num_approx(gee, "EX1_GEE_DFM", 3, tol = 0)
  expect_manual_num_approx(gee, "EX1_GEE_CHI2", 4241.04, tol = 1e-2)
  expect_manual_num_approx(gee, "EX1_GEE_P", 0, tol = 1e-4)
  expect_manual_num_approx(gee, "EX1_GEE_PHI", 0.1408958, tol = 1e-5)
  expect_manual_num_approx(gee, "EX1_GEE_DFPEAR", 16081, tol = 0)
  expect_manual_num_approx(gee, "EX1_GEE_DEV", 2265.75, tol = 1e-2)
  expect_manual_num_approx(gee, "EX1_GEE_DISPERS", 0.1408958, tol = 1e-5)
  expect_manual_num_approx(gee, "EX1_GEE_GMIN", 1, tol = 0)
  expect_manual_num_approx(gee, "EX1_GEE_GAVG", 4.1, tol = 0.05)
  expect_manual_num_approx(gee, "EX1_GEE_GMAX", 9, tol = 0)
})

test_that("xtgee: manual example 2 (exchangeable, xtreg mle, xtreg re, robust)", {
  res <- run_manual_example(
    c(
      'use "nlswork2.dta", clear',
      'display "EX2_GEE_START"',
      "xtgee ln_w grade age c.age#c.age, nolog",
      'display "EX2_GEE_CORR=" e(corr)',
      'display "EX2_GEE_CHI2=" e(chi2)',
      'display "EX2_GEE_PHI=" e(phi)',
      'display "EX2_GEE_END"',
      'display "EX2_MLE_START"',
      "xtreg ln_w grade age c.age#c.age, mle",
      'display "EX2_MLE_LL=" e(ll)',
      'display "EX2_MLE_CHI2=" e(chi2)',
      'display "EX2_MLE_SIGMAU=" e(sigma_u)',
      'display "EX2_MLE_SIGMAE=" e(sigma_e)',
      'display "EX2_MLE_RHO=" e(rho)',
      'display "EX2_MLE_END"',
      'display "EX2_RE_START"',
      "xtreg ln_w grade age c.age#c.age, re",
      'display "EX2_RE_CHI2=" e(chi2)',
      'display "EX2_RE_R2W=" e(r2_w)',
      'display "EX2_RE_R2B=" e(r2_b)',
      'display "EX2_RE_R2O=" e(r2_o)',
      'display "EX2_RE_SIGMAU=" e(sigma_u)',
      'display "EX2_RE_SIGMAE=" e(sigma_e)',
      'display "EX2_RE_RHO=" e(rho)',
      'display "EX2_RE_END"',
      'display "EX2_ROB_START"',
      "xtgee ln_w grade age c.age#c.age, vce(robust) nolog",
      'display "EX2_ROB_VCE=" e(vce)',
      'display "EX2_ROB_VCETYPE=" e(vcetype)',
      'display "EX2_ROB_CHI2=" e(chi2)',
      'display "EX2_ROB_PHI=" e(phi)',
      'display "EX2_ROB_END"'
    ),
    data = "nlswork2"
  )

  expect_identical(res$status, 0L, info = res$output)

  # (2a) xtgee exchangeable
  g <- manual_section(res, "EX2_GEE_START", "EX2_GEE_END")
  expect_manual_output_match(g, "GEE population-averaged model\\s+Number of obs\\s*=\\s*16,085")
  expect_manual_output_match(g, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*3,913")
  expect_manual_output_match(g, "Family:\\s+Gaussian")
  expect_manual_output_match(g, "Link:\\s+Identity\\s+min\\s*=\\s*1")
  expect_manual_output_match(g, "Correlation:\\s+exchangeable\\s+avg\\s*=\\s*4\\.1")
  expect_manual_output_match(g, "\\bmax\\s*=\\s*9")
  expect_manual_output_match(g, "Wald chi2\\(3\\)\\s*=\\s*2918\\.26")
  expect_manual_output_match(g, "Scale parameter\\s*=\\s*\\.1416586\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(g, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0717731, 0.00211, 34.02, 0.000, 0.0676377, 0.0759086), tol = 1e-3, label = "exch grade")
  expect_manual_row_approx(g, "^\\s*age\\s*[|│]?\\s*",
    c(0.1077645, 0.006885, 15.65, 0.000, 0.0942701, 0.1212589), tol = 1e-3, label = "exch age")
  expect_manual_row_approx(g, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0016381, 0.0001362, -12.03, 0.000, -0.001905, -0.0013712), tol = 1e-3, label = "exch c.age#c.age")
  expect_manual_row_approx(g, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.9480449, 0.0869277, -10.91, 0.000, -1.11842, -0.7776698), tol = 1e-3, label = "exch _cons")
  expect_manual_output_match(g, "^EX2_GEE_CORR=exchangeable$")
  expect_manual_num_approx(g, "EX2_GEE_CHI2", 2918.26, tol = 1e-2)
  expect_manual_num_approx(g, "EX2_GEE_PHI", 0.1416586, tol = 1e-5)

  # (2b) xtreg, mle
  mle <- manual_section(res, "EX2_MLE_START", "EX2_MLE_END")
  expect_manual_output_match(mle, "Random-effects ML regression\\s+Number of obs\\s*=\\s*16,085")
  expect_manual_output_match(mle, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*3,913")
  expect_manual_output_match(mle, "LR chi2\\(3\\)\\s*=\\s*2592\\.94")
  expect_manual_output_match(mle, "Log likelihood\\s*=\\s*-4562\\.3525\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(mle, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0717747, 0.002142, 33.51, 0.000, 0.0675765, 0.075973), tol = 1e-3, label = "mle grade")
  expect_manual_row_approx(mle, "^\\s*age\\s*[|│]?\\s*",
    c(0.1077899, 0.0068266, 15.79, 0.000, 0.0944101, 0.1211697), tol = 1e-3, label = "mle age")
  expect_manual_row_approx(mle, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0016364, 0.000135, -12.12, 0.000, -0.0019011, -0.0013718), tol = 1e-3, label = "mle c.age#c.age")
  expect_manual_row_approx(mle, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.9500833, 0.086384, -11.00, 0.000, -1.119393, -0.7807737), tol = 1e-3, label = "mle _cons")
  expect_manual_row_approx(mle, "^\\s*/sigma_u\\s*[|│]?\\s*",
    c(0.2689639, 0.0040854, 0.2610748, 0.2770915), tol = 1e-4, label = "mle /sigma_u")
  expect_manual_row_approx(mle, "^\\s*/sigma_e\\s*[|│]?\\s*",
    c(0.2669944, 0.0017113, 0.2636613, 0.2703696), tol = 1e-4, label = "mle /sigma_e")
  expect_manual_row_approx(mle, "^\\s*rho\\s*[|│]?\\s*",
    c(0.5036748, 0.0086449, 0.4867329, 0.52061), tol = 1e-4, label = "mle rho")
  expect_manual_output_match(mle, "LR test of sigma_u=0:\\s*chibar2\\(01\\)\\s*=\\s*4996\\.22\\s+Prob >= chibar2\\s*=\\s*0\\.000")
  expect_manual_num_approx(mle, "EX2_MLE_LL", -4562.3525, tol = 1e-2)
  expect_manual_num_approx(mle, "EX2_MLE_CHI2", 2592.94, tol = 1e-2)
  expect_manual_num_approx(mle, "EX2_MLE_SIGMAU", 0.2689639, tol = 1e-4)
  expect_manual_num_approx(mle, "EX2_MLE_SIGMAE", 0.2669944, tol = 1e-4)
  expect_manual_num_approx(mle, "EX2_MLE_RHO", 0.5036748, tol = 1e-4)

  # (2c) xtreg, re
  re <- manual_section(res, "EX2_RE_START", "EX2_RE_END")
  expect_manual_output_match(re, "Random-effects GLS regression\\s+Number of obs\\s*=\\s*16,085")
  expect_manual_output_match(re, "Group variable:\\s+idcode\\s+Number of groups\\s*=\\s*3,913")
  expect_manual_output_match(re, "Within\\s*=\\s*0\\.0983")
  expect_manual_output_match(re, "Between\\s*=\\s*0\\.2946")
  expect_manual_output_match(re, "Overall\\s*=\\s*0\\.2076")
  expect_manual_output_match(re, "Wald chi2\\(3\\)\\s*=\\s*2875\\.02")
  expect_manual_output_match(re, "corr\\(u_i,\\s*X\\)\\s*=\\s*0 \\(assumed\\)\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(re, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0717757, 0.0021666, 33.13, 0.000, 0.0675294, 0.0760221), tol = 1e-3, label = "re grade")
  expect_manual_row_approx(re, "^\\s*age\\s*[|│]?\\s*",
    c(0.1078042, 0.0068125, 15.82, 0.000, 0.0944519, 0.1211566), tol = 1e-3, label = "re age")
  expect_manual_row_approx(re, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0016355, 0.0001347, -12.14, 0.000, -0.0018996, -0.0013714), tol = 1e-3, label = "re c.age#c.age")
  expect_manual_row_approx(re, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.9512118, 0.0863139, -11.02, 0.000, -1.120384, -0.7820397), tol = 1e-3, label = "re _cons")
  expect_manual_row_approx(re, "^\\s*sigma_u\\s*[|│]?\\s*", 0.27383747, tol = 1e-4, label = "re sigma_u")
  expect_manual_row_approx(re, "^\\s*sigma_e\\s*[|│]?\\s*", 0.26624266, tol = 1e-4, label = "re sigma_e")
  expect_manual_row_approx(re, "^\\s*rho\\s*[|│]?\\s*", 0.51405959, tol = 1e-4, label = "re rho")
  expect_manual_num_approx(re, "EX2_RE_CHI2", 2875.02, tol = 1e-2)
  expect_manual_num_approx(re, "EX2_RE_R2W", 0.0983, tol = 1e-4)
  expect_manual_num_approx(re, "EX2_RE_R2B", 0.2946, tol = 1e-4)
  expect_manual_num_approx(re, "EX2_RE_R2O", 0.2076, tol = 1e-4)
  expect_manual_num_approx(re, "EX2_RE_SIGMAU", 0.27383747, tol = 1e-5)
  expect_manual_num_approx(re, "EX2_RE_SIGMAE", 0.26624266, tol = 1e-5)
  expect_manual_num_approx(re, "EX2_RE_RHO", 0.51405959, tol = 1e-5)

  # (2d) xtgee vce(robust)
  rob <- manual_section(res, "EX2_ROB_START", "EX2_ROB_END")
  expect_manual_output_match(rob, "Wald chi2\\(3\\)\\s*=\\s*2031\\.28")
  expect_manual_output_match(rob, "Scale parameter\\s*=\\s*\\.1416586\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(rob, "Std\\. err\\. adjusted for clustering on idcode")
  expect_manual_output_match(rob, "Robust")
  expect_manual_row_approx(rob, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0717731, 0.0023341, 30.75, 0.000, 0.0671983, 0.0763479), tol = 1e-3, label = "rob grade")
  expect_manual_row_approx(rob, "^\\s*age\\s*[|│]?\\s*",
    c(0.1077645, 0.0098097, 10.99, 0.000, 0.0885379, 0.1269911), tol = 1e-3, label = "rob age")
  expect_manual_row_approx(rob, "^\\s*c\\.age#c\\.age\\s*[|│]?\\s*",
    c(-0.0016381, 0.0001964, -8.34, 0.000, -0.002023, -0.0012532), tol = 1e-3, label = "rob c.age#c.age")
  expect_manual_row_approx(rob, "^\\s*_cons\\s*[|│]?\\s*",
    c(-0.9480449, 0.1195009, -7.93, 0.000, -1.182262, -0.7138274), tol = 1e-3, label = "rob _cons")
  expect_manual_output_match(rob, "^EX2_ROB_VCE=robust$")
  expect_manual_output_match(rob, "^EX2_ROB_VCETYPE=Robust$")
  expect_manual_num_approx(rob, "EX2_ROB_CHI2", 2031.28, tol = 1e-2)
  expect_manual_num_approx(rob, "EX2_ROB_PHI", 0.1416586, tol = 1e-5)
})
