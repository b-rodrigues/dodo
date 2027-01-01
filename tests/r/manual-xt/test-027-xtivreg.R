# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtivreg
# https://www.stata.com/manuals/xtxtivreg.pdf
#
# Example 1 (nlswork.dta, 19,007 obs, 4,134 panels):
#   use https://www.stata-press.com/data/r19/nlswork
#   xtreg ln_w age c.age#c.age tenure not_smsa union south, fe
#   xtivreg ln_w age c.age#c.age not_smsa (tenure = union south), fe
#
# Example 2 (nlswork.dta, 19,007 obs, 4,134 panels):
#   xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re
#   xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re ec2sls
#   xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re nosa
#
# Example 3 (abdata.dta, 471 obs, 140 panels):
#   use https://www.stata-press.com/data/r19/abdata
#   xtivreg n l2.n l(0/1).w l(0/2).(k ys) yr1981-yr1984 (l.n = l3.n), fd vce(robust)

test_that("xtivreg: manual example 1 baseline xtreg, fe and FE2SLS", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      'display "XTREG_START"',
      "xtreg ln_w age c.age#c.age tenure not_smsa union south, fe",
      'display "XTREG_END"',
      'display "FE_START"',
      "xtivreg ln_w age c.age#c.age not_smsa (tenure = union south), fe",
      'display "FE_END"',
      'display "FE_N=" e(N)',
      'display "FE_NG=" e(N_g)',
      'display "FE_DFM=" e(df_m)',
      'display "FE_DFA=" e(df_a)',
      'display "FE_DFRZ=" e(df_rz)',
      'display "FE_GMIN=" e(g_min)',
      'display "FE_GAVG=" e(g_avg)',
      'display "FE_GMAX=" e(g_max)',
      'display "FE_CORR=" e(corr)',
      'display "FE_SIGMAU=" e(sigma_u)',
      'display "FE_SIGMAE=" e(sigma_e)',
      'display "FE_RHO=" e(rho)',
      'display "FE_R2B=" e(r2_b)',
      'display "FE_R2O=" e(r2_o)',
      'display "FE_CHI2=" e(chi2)',
      'display "FE_CHI2P=" e(chi2_p)',
      'display "FE_FF=" e(F_f)',
      'display "FE_FFP=" e(F_fp)',
      'display "FE_RANK=" e(rank)',
      'display "FE_CMD=" e(cmd)',
      'display "FE_MODEL=" e(model)',
      'display "FE_DEPVAR=" e(depvar)',
      'display "FE_IVAR=" e(ivar)',
      'display "FE_ENDOG=" e(endog)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # Baseline xtreg, fe
  xr <- manual_section(res, "XTREG_START", "XTREG_END")
  expect_manual_output_match(xr, "Fixed-effects \\(within\\) regression")
  expect_manual_output_match(xr, "Number of obs\\s*=\\s*19,007")
  expect_manual_output_match(xr, "Group variable:\\s*idcode")
  expect_manual_output_match(xr, "Number of groups\\s*=\\s*4,134")
  expect_manual_output_match(xr, "Within\\s*=\\s*0\\.1333")
  expect_manual_output_match(xr, "Between\\s*=\\s*0\\.2375")
  expect_manual_output_match(xr, "Overall\\s*=\\s*0\\.2031")
  expect_manual_output_match(xr, "F\\(6,\\s*14867\\)\\s*=\\s*381\\.19")
  expect_manual_output_match(xr, "corr\\(u_i, Xb\\)\\s*=\\s*0\\.2074")
  expect_manual_output_match(xr, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_row_approx(xr, "^\\s*age\\s+", c(0.0311984, 0.0033902, 9.20, 0.000, 0.0245533, 0.0378436), tol = ci_tol, label = "xtreg age")
  expect_manual_row_approx(xr, "^\\s*c\\.age#c\\.age\\s+", c(-0.0003457, 0.0000543, -6.37, 0.000, -0.0004522, -0.0002393), tol = ci_tol, label = "xtreg c.age#c.age")
  expect_manual_row_approx(xr, "^\\s*tenure\\s+", c(0.0176205, 0.0008099, 21.76, 0.000, 0.0160331, 0.0192079), tol = ci_tol, label = "xtreg tenure")
  expect_manual_row_approx(xr, "^\\s*not_smsa\\s+", c(-0.0972535, 0.0125377, -7.76, 0.000, -0.1218289, -0.072678), tol = ci_tol, label = "xtreg not_smsa")
  expect_manual_row_approx(xr, "^\\s*union\\s+", c(0.0975672, 0.0069844, 13.97, 0.000, 0.0838769, 0.1112576), tol = ci_tol, label = "xtreg union")
  expect_manual_row_approx(xr, "^\\s*south\\s+", c(-0.0620932, 0.013327, -4.66, 0.000, -0.0882158, -0.0359706), tol = ci_tol, label = "xtreg south")
  expect_manual_row_approx(xr, "^\\s*_cons\\s+", c(1.091612, 0.0523126, 20.87, 0.000, 0.9890729, 1.194151), tol = ci_tol, label = "xtreg _cons")
  expect_manual_row_approx(xr, "^\\s*sigma_u\\s+", c(0.3910683), tol = 1e-4, label = "xtreg sigma_u")
  expect_manual_row_approx(xr, "^\\s*sigma_e\\s+", c(0.25545969), tol = 1e-4, label = "xtreg sigma_e")
  expect_manual_row_approx(xr, "^\\s*rho\\s+", c(0.70091004), tol = 1e-4, label = "xtreg rho")
  expect_manual_output_match(xr, "F test that all u_i=0:\\s*F\\(4133,\\s*14867\\)\\s*=\\s*8\\.31\\s+Prob > F\\s*=\\s*0\\.0000")

  # xtivreg, fe
  fe <- manual_section(res, "FE_START", "FE_END")
  expect_manual_output_match(fe, "Fixed-effects \\(within\\) IV regression")
  expect_manual_output_match(fe, "Number of obs\\s*=\\s*19,007")
  expect_manual_output_match(fe, "Group variable:\\s*idcode")
  expect_manual_output_match(fe, "Number of groups\\s*=\\s*4,134")
  expect_manual_output_match(fe, "Within\\s*=\\s*\\.")
  expect_manual_output_match(fe, "Between\\s*=\\s*0\\.1304")
  expect_manual_output_match(fe, "Overall\\s*=\\s*0\\.0897")
  expect_manual_output_match(fe, "min\\s*=\\s*1")
  expect_manual_output_match(fe, "avg\\s*=\\s*4\\.6")
  expect_manual_output_match(fe, "max\\s*=\\s*12")
  expect_manual_output_match(fe, "Wald chi2\\(4\\)\\s*=\\s*147926\\.58")
  expect_manual_output_match(fe, "corr\\(u_i, Xb\\)\\s*=\\s*-0\\.6843")
  expect_manual_output_match(fe, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(fe, "^\\s*tenure\\s+", c(0.2403531, 0.0373419, 6.44, 0.000, 0.1671643, 0.3135419), tol = ci_tol, label = "FE tenure")
  expect_manual_row_approx(fe, "^\\s*age\\s+", c(0.0118437, 0.0090032, 1.32, 0.188, -0.0058023, 0.0294897), tol = ci_tol, label = "FE age")
  expect_manual_row_approx(fe, "^\\s*c\\.age#c\\.age\\s+", c(-0.0012145, 0.0001968, -6.17, 0.000, -0.0016003, -0.0008286), tol = ci_tol, label = "FE c.age#c.age")
  expect_manual_row_approx(fe, "^\\s*not_smsa\\s+", c(-0.0167178, 0.0339236, -0.49, 0.622, -0.0832069, 0.0497713), tol = ci_tol, label = "FE not_smsa")
  expect_manual_row_approx(fe, "^\\s*_cons\\s+", c(1.678287, 0.1626657, 10.32, 0.000, 1.359468, 1.997106), tol = ci_tol, label = "FE _cons")
  expect_manual_row_approx(fe, "^\\s*sigma_u\\s+", c(0.70661941), tol = 1e-4, label = "FE sigma_u")
  expect_manual_row_approx(fe, "^\\s*sigma_e\\s+", c(0.63029359), tol = 1e-4, label = "FE sigma_e")
  expect_manual_row_approx(fe, "^\\s*rho\\s+", c(0.55690561), tol = 1e-4, label = "FE rho")
  expect_manual_output_match(fe, "F test that all u_i=0:\\s*F\\(4133,\\s*14869\\)\\s*=\\s*1\\.44\\s+Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(fe, "Endogenous:\\s*tenure")
  expect_manual_output_match(fe, "Exogenous:\\s*age c\\.age#c\\.age not_smsa union south")

  # Stored e() results for FE
  expect_manual_num_approx(res, "FE_N", 19007, tol = 0)
  expect_manual_num_approx(res, "FE_NG", 4134, tol = 0)
  expect_manual_num_approx(res, "FE_DFM", 4, tol = 0)
  expect_manual_num_approx(res, "FE_DFA", 4133, tol = 0)
  expect_manual_num_approx(res, "FE_DFRZ", 14869, tol = 0)
  expect_manual_num_approx(res, "FE_GMIN", 1, tol = 0)
  expect_manual_num_approx(res, "FE_GAVG", 4.6, tol = 0.05)
  expect_manual_num_approx(res, "FE_GMAX", 12, tol = 0)
  expect_manual_num_approx(res, "FE_CORR", -0.6843, tol = 1e-4)
  expect_manual_num_approx(res, "FE_SIGMAU", 0.70661941, tol = 1e-4)
  expect_manual_num_approx(res, "FE_SIGMAE", 0.63029359, tol = 1e-4)
  expect_manual_num_approx(res, "FE_RHO", 0.55690561, tol = 1e-4)
  expect_manual_num_approx(res, "FE_R2B", 0.1304, tol = 1e-4)
  expect_manual_num_approx(res, "FE_R2O", 0.0897, tol = 1e-4)
  expect_manual_num_approx(res, "FE_CHI2", 147926.58, tol = 1e-2)
  expect_lt(manual_num(res, "FE_CHI2P"), 1e-4)
  expect_manual_num_approx(res, "FE_FF", 1.44, tol = 1e-2)
  expect_lt(manual_num(res, "FE_FFP"), 1e-4)
  expect_identical(manual_tag(res, "FE_CMD"), "xtivreg")
  expect_identical(manual_tag(res, "FE_MODEL"), "fe")
  expect_identical(manual_tag(res, "FE_DEPVAR"), "ln_wage")
  expect_identical(manual_tag(res, "FE_IVAR"), "idcode")
  expect_identical(manual_tag(res, "FE_ENDOG"), "tenure")
})

test_that("xtivreg: manual example 2 G2SLS, EC2SLS, and nosa random-effects models", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      'display "G2_START"',
      "xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re",
      'display "G2_END"',
      'display "G2_MODEL=" e(model)',
      'display "G2_CHI2=" e(chi2)',
      'display "G2_SIGMAU=" e(sigma_u)',
      'display "G2_SIGMAE=" e(sigma_e)',
      'display "G2_RHO=" e(rho)',
      'display "G2_R2W=" e(r2_w)',
      'display "G2_R2B=" e(r2_b)',
      'display "G2_R2O=" e(r2_o)',
      'display "EC_START"',
      "xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re ec2sls",
      'display "EC_END"',
      'display "EC_MODEL=" e(model)',
      'display "EC_CHI2=" e(chi2)',
      'display "EC_SIGMAU=" e(sigma_u)',
      'display "EC_SIGMAE=" e(sigma_e)',
      'display "EC_RHO=" e(rho)',
      'display "NS_START"',
      "xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re nosa",
      'display "NS_END"',
      'display "NS_MODEL=" e(model)',
      'display "NS_CHI2=" e(chi2)',
      'display "NS_SIGMAU=" e(sigma_u)',
      'display "NS_SIGMAE=" e(sigma_e)',
      'display "NS_RHO=" e(rho)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # G2SLS
  g2 <- manual_section(res, "G2_START", "G2_END")
  expect_manual_output_match(g2, "G2SLS random-effects IV regression")
  expect_manual_output_match(g2, "Number of obs\\s*=\\s*19,007")
  expect_manual_output_match(g2, "Number of groups\\s*=\\s*4,134")
  expect_manual_output_match(g2, "Within\\s*=\\s*0\\.0664")
  expect_manual_output_match(g2, "Between\\s*=\\s*0\\.2098")
  expect_manual_output_match(g2, "Overall\\s*=\\s*0\\.1463")
  expect_manual_output_match(g2, "Wald chi2\\(5\\)\\s*=\\s*1446\\.37")
  expect_manual_output_match(g2, "corr\\(u_i, X\\)\\s*=\\s*0 \\(assumed\\)")
  expect_manual_output_match(g2, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(g2, "^\\s*tenure\\s+", c(0.1391798, 0.0078756, 17.67, 0.000, 0.123744, 0.1546157), tol = ci_tol, label = "G2 tenure")
  expect_manual_row_approx(g2, "^\\s*age\\s+", c(0.0279649, 0.0054182, 5.16, 0.000, 0.0173454, 0.0385843), tol = ci_tol, label = "G2 age")
  expect_manual_row_approx(g2, "^\\s*c\\.age#c\\.age\\s+", c(-0.0008357, 0.0000871, -9.60, 0.000, -0.0010063, -0.000665), tol = ci_tol, label = "G2 c.age#c.age")
  expect_manual_row_approx(g2, "^\\s*not_smsa\\s+", c(-0.2235103, 0.0111371, -20.07, 0.000, -0.2453386, -0.2016821), tol = ci_tol, label = "G2 not_smsa")
  expect_manual_row_approx(g2, "^\\s*Black\\s+", c(-0.2078613, 0.0125803, -16.52, 0.000, -0.2325183, -0.1832044), tol = ci_tol, label = "G2 Black")
  expect_manual_row_approx(g2, "^\\s*_cons\\s+", c(1.337684, 0.0844988, 15.83, 0.000, 1.172069, 1.503299), tol = ci_tol, label = "G2 _cons")
  expect_manual_row_approx(g2, "^\\s*sigma_u\\s+", c(0.36582493), tol = 1e-4, label = "G2 sigma_u")
  expect_manual_row_approx(g2, "^\\s*sigma_e\\s+", c(0.63031479), tol = 1e-4, label = "G2 sigma_e")
  expect_manual_row_approx(g2, "^\\s*rho\\s+", c(0.25197078), tol = 1e-4, label = "G2 rho")
  expect_manual_output_match(g2, "Endogenous:\\s*tenure")
  expect_manual_output_match(g2, "Exogenous:\\s*age c\\.age#c\\.age not_smsa 2\\.race union birth_yr south")
  expect_identical(manual_tag(res, "G2_MODEL"), "g2sls")
  expect_manual_num_approx(res, "G2_CHI2", 1446.37, tol = 1e-2)
  expect_manual_num_approx(res, "G2_SIGMAU", 0.36582493, tol = 1e-4)
  expect_manual_num_approx(res, "G2_SIGMAE", 0.63031479, tol = 1e-4)
  expect_manual_num_approx(res, "G2_RHO", 0.25197078, tol = 1e-4)
  expect_manual_num_approx(res, "G2_R2W", 0.0664, tol = 1e-4)
  expect_manual_num_approx(res, "G2_R2B", 0.2098, tol = 1e-4)
  expect_manual_num_approx(res, "G2_R2O", 0.1463, tol = 1e-4)

  # EC2SLS
  ec <- manual_section(res, "EC_START", "EC_END")
  expect_manual_output_match(ec, "EC2SLS random-effects IV regression")
  expect_manual_output_match(ec, "Within\\s*=\\s*0\\.0898")
  expect_manual_output_match(ec, "Between\\s*=\\s*0\\.2608")
  expect_manual_output_match(ec, "Overall\\s*=\\s*0\\.1926")
  expect_manual_output_match(ec, "Wald chi2\\(5\\)\\s*=\\s*2721\\.92")
  expect_manual_row_approx(ec, "^\\s*tenure\\s+", c(0.064822, 0.0025647, 25.27, 0.000, 0.0597953, 0.0698486), tol = ci_tol, label = "EC tenure")
  expect_manual_row_approx(ec, "^\\s*age\\s+", c(0.0380048, 0.0039549, 9.61, 0.000, 0.0302534, 0.0457562), tol = ci_tol, label = "EC age")
  expect_manual_row_approx(ec, "^\\s*c\\.age#c\\.age\\s+", c(-0.0006676, 0.0000632, -10.56, 0.000, -0.0007915, -0.0005438), tol = ci_tol, label = "EC c.age#c.age")
  expect_manual_row_approx(ec, "^\\s*not_smsa\\s+", c(-0.2298961, 0.0082993, -27.70, 0.000, -0.2461625, -0.2136297), tol = ci_tol, label = "EC not_smsa")
  expect_manual_row_approx(ec, "^\\s*Black\\s+", c(-0.1823627, 0.0092005, -19.82, 0.000, -0.2003954, -0.16433), tol = ci_tol, label = "EC Black")
  expect_manual_row_approx(ec, "^\\s*_cons\\s+", c(1.110564, 0.0606538, 18.31, 0.000, 0.9916849, 1.229443), tol = ci_tol, label = "EC _cons")
  expect_manual_row_approx(ec, "^\\s*sigma_u\\s+", c(0.36582493), tol = 1e-4, label = "EC sigma_u")
  expect_manual_row_approx(ec, "^\\s*sigma_e\\s+", c(0.63031479), tol = 1e-4, label = "EC sigma_e")
  expect_manual_row_approx(ec, "^\\s*rho\\s+", c(0.25197078), tol = 1e-4, label = "EC rho")
  expect_identical(manual_tag(res, "EC_MODEL"), "ec2sls")
  expect_manual_num_approx(res, "EC_CHI2", 2721.92, tol = 1e-2)
  expect_manual_num_approx(res, "EC_SIGMAU", 0.36582493, tol = 1e-4)
  expect_manual_num_approx(res, "EC_SIGMAE", 0.63031479, tol = 1e-4)
  expect_manual_num_approx(res, "EC_RHO", 0.25197078, tol = 1e-4)

  # G2SLS with nosa
  ns <- manual_section(res, "NS_START", "NS_END")
  expect_manual_output_match(ns, "G2SLS random-effects IV regression")
  expect_manual_output_match(ns, "Within\\s*=\\s*0\\.0664")
  expect_manual_output_match(ns, "Between\\s*=\\s*0\\.2098")
  expect_manual_output_match(ns, "Overall\\s*=\\s*0\\.1463")
  expect_manual_output_match(ns, "Wald chi2\\(5\\)\\s*=\\s*1446\\.93")
  expect_manual_row_approx(ns, "^\\s*tenure\\s+", c(0.1391859, 0.007873, 17.68, 0.000, 0.1237552, 0.1546166), tol = ci_tol, label = "nosa tenure")
  expect_manual_row_approx(ns, "^\\s*age\\s+", c(0.0279697, 0.005419, 5.16, 0.000, 0.0173486, 0.0385909), tol = ci_tol, label = "nosa age")
  expect_manual_row_approx(ns, "^\\s*c\\.age#c\\.age\\s+", c(-0.0008357, 0.0000871, -9.60, 0.000, -0.0010064, -0.000665), tol = ci_tol, label = "nosa c.age#c.age")
  expect_manual_row_approx(ns, "^\\s*not_smsa\\s+", c(-0.2235738, 0.0111344, -20.08, 0.000, -0.2453967, -0.2017508), tol = ci_tol, label = "nosa not_smsa")
  expect_manual_row_approx(ns, "^\\s*Black\\s+", c(-0.2078733, 0.0125751, -16.53, 0.000, -0.2325201, -0.1832265), tol = ci_tol, label = "nosa Black")
  expect_manual_row_approx(ns, "^\\s*_cons\\s+", c(1.337522, 0.0845083, 15.83, 0.000, 1.171889, 1.503155), tol = ci_tol, label = "nosa _cons")
  expect_manual_row_approx(ns, "^\\s*sigma_u\\s+", c(0.36535633), tol = 1e-4, label = "nosa sigma_u")
  expect_manual_row_approx(ns, "^\\s*sigma_e\\s+", c(0.63020883), tol = 1e-4, label = "nosa sigma_e")
  expect_manual_row_approx(ns, "^\\s*rho\\s+", c(0.2515512), tol = 1e-4, label = "nosa rho")
  expect_identical(manual_tag(res, "NS_MODEL"), "g2sls")
  expect_manual_num_approx(res, "NS_CHI2", 1446.93, tol = 1e-2)
  expect_manual_num_approx(res, "NS_SIGMAU", 0.36535633, tol = 1e-4)
  expect_manual_num_approx(res, "NS_SIGMAE", 0.63020883, tol = 1e-4)
  expect_manual_num_approx(res, "NS_RHO", 0.2515512, tol = 1e-4)
})

test_that("xtivreg: manual example 3 Anderson-Hsiao FD2SLS with robust VCE", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "FD_START"',
      "xtivreg n l2.n l(0/1).w l(0/2).(k ys) yr1981-yr1984 (l.n = l3.n), fd vce(robust)",
      'display "FD_END"',
      'display "FD_N=" e(N)',
      'display "FD_NG=" e(N_g)',
      'display "FD_NCLUST=" e(N_clust)',
      'display "FD_DFM=" e(df_m)',
      'display "FD_GMIN=" e(g_min)',
      'display "FD_GAVG=" e(g_avg)',
      'display "FD_GMAX=" e(g_max)',
      'display "FD_CORR=" e(corr)',
      'display "FD_SIGMAU=" e(sigma_u)',
      'display "FD_SIGMAE=" e(sigma_e)',
      'display "FD_RHO=" e(rho)',
      'display "FD_R2W=" e(r2_w)',
      'display "FD_R2B=" e(r2_b)',
      'display "FD_R2O=" e(r2_o)',
      'display "FD_CHI2=" e(chi2)',
      'display "FD_CMD=" e(cmd)',
      'display "FD_MODEL=" e(model)',
      'display "FD_DEPVAR=" e(depvar)',
      'display "FD_IVAR=" e(ivar)',
      'display "FD_TVAR=" e(tvar)',
      'display "FD_VCE=" e(vce)',
      'display "FD_CLUSTVAR=" e(clustvar)'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)
  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  fd <- manual_section(res, "FD_START", "FD_END")
  expect_manual_output_match(fd, "First-differenced IV regression")
  expect_manual_output_match(fd, "Group variable:\\s*id")
  expect_manual_output_match(fd, "Number of obs\\s*=\\s*471")
  expect_manual_output_match(fd, "Time variable:\\s*year")
  expect_manual_output_match(fd, "Number of groups\\s*=\\s*140")
  # Exact R oracle for the published [XT] xtivreg p. 21 level-scale auxiliary formulas.
  # Note: Stata 19's printed header (Within=0.0141, Between=0.9165, Overall=0.9892,
  # corr=0.9239, sigma_u=0.29069213) cannot arise from those formulas on any single
  # (y, Xb) vector (Cauchy-Schwarz: Overall=0.9892 > max(Between=0.9165, Within=0.0141)).
  ab <- as.data.frame(haven::read_dta(manual_data_path("abdata")))
  ab <- ab[order(ab$id, ab$year), ]
  lag_p <- function(v, k = 1) {
    out <- rep(NA_real_, length(v))
    idx <- match(paste(ab$id, ab$year - k, sep = "_"), paste(ab$id, ab$year, sep = "_"))
    out[!is.na(idx)] <- v[idx[!is.na(idx)]]
    out
  }
  diff_p <- function(v) v - lag_p(v, 1)
  Z_lvl <- cbind(
    ln = lag_p(ab$n, 1), l2n = lag_p(ab$n, 2),
    w = ab$w, lw = lag_p(ab$w, 1),
    k = ab$k, lk = lag_p(ab$k, 1), l2k = lag_p(ab$k, 2),
    ys = ab$ys, lys = lag_p(ab$ys, 1), l2ys = lag_p(ab$ys, 2),
    yr1981 = ab$yr1981, yr1982 = ab$yr1982, yr1983 = ab$yr1983, yr1984 = ab$yr1984
  )
  X_lvl <- cbind(Z_lvl[, -1], l3n = lag_p(ab$n, 3))
  dy <- diff_p(ab$n); dZ <- apply(Z_lvl, 2, diff_p); dX <- apply(X_lvl, 2, diff_p)
  ok <- !is.na(dy) & complete.cases(dZ) & complete.cases(dX)
  y1 <- dy[ok]; Z1 <- cbind(dZ[ok, ], 1); X1 <- cbind(dX[ok, ], 1); id1 <- ab$id[ok]
  Zhat <- qr.fitted(qr(X1), Z1)
  b_fd <- qr.solve(Zhat, y1)
  yl <- ab$n[ok]; xb_l <- as.numeric(Z_lvl[ok, ] %*% b_fd[1:14])
  r2_w_or <- cor(yl - ave(yl, id1), xb_l - ave(xb_l, id1))^2
  r2_b_or <- cor(tapply(yl, id1, mean), tapply(xb_l, id1, mean))^2
  r2_o_or <- cor(yl, xb_l)^2
  u_obs_or <- ave(yl - xb_l, id1)
  corr_or <- cor(u_obs_or, xb_l)
  sigma_u_or <- sd(tapply(yl - xb_l, id1, mean))
  e_fd <- y1 - as.numeric(Z1 %*% b_fd)
  sigma_e_or <- sqrt(sum(e_fd^2) / (length(unique(id1)) - 1))
  rho_or <- sigma_u_or^2 / (sigma_u_or^2 + sigma_e_or^2)

  expect_manual_output_match(fd, sprintf("Within\\s*=\\s*%.4f", r2_w_or))
  expect_manual_output_match(fd, sprintf("Between\\s*=\\s*%.4f", r2_b_or))
  expect_manual_output_match(fd, sprintf("Overall\\s*=\\s*%.4f", r2_o_or))
  expect_manual_output_match(fd, "min\\s*=\\s*3")
  expect_manual_output_match(fd, "avg\\s*=\\s*3\\.4")
  expect_manual_output_match(fd, "max\\s*=\\s*5")
  expect_manual_output_match(fd, "Wald chi2\\(14\\)\\s*=\\s*259\\.49")
  expect_manual_output_match(fd, sprintf("corr\\(u_i, Xb\\)\\s*=\\s*%.4f", corr_or))
  expect_manual_output_match(fd, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(fd, "Std\\. err\\. adjusted for 140 clusters in id")

  expect_manual_row_approx(fd, "^\\s*LD\\.\\s+", c(1.422765, 1.019992, 1.39, 0.163, -0.5763824, 3.421913), tol = ci_tol, rel_tol = 1e-4, occurrence = 1, label = "FD LD.n")
  expect_manual_row_approx(fd, "^\\s*L2D\\.\\s+", c(-0.1645517, 0.1300598, -1.27, 0.206, -0.4194643, 0.0903609), tol = ci_tol, occurrence = 1, label = "FD L2D.n")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(-0.7524675, 0.2341305, -3.21, 0.001, -1.211355, -0.29358), tol = ci_tol, occurrence = 1, label = "FD D1.w")
  expect_manual_row_approx(fd, "^\\s*LD\\.\\s+", c(0.9627611, 0.7828358, 1.23, 0.219, -0.5715688, 2.497091), tol = ci_tol, occurrence = 2, label = "FD LD.w")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(0.3221686, 0.1066645, 3.02, 0.003, 0.1131099, 0.5312273), tol = ci_tol, occurrence = 2, label = "FD D1.k")
  expect_manual_row_approx(fd, "^\\s*LD\\.\\s+", c(-0.3248778, 0.3933448, -0.83, 0.409, -1.095819, 0.4460637), tol = ci_tol, occurrence = 3, label = "FD LD.k")
  expect_manual_row_approx(fd, "^\\s*L2D\\.\\s+", c(-0.0953947, 0.1257672, -0.76, 0.448, -0.3418938, 0.1511045), tol = ci_tol, occurrence = 2, label = "FD L2D.k")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(0.7660906, 0.3172664, 2.41, 0.016, 0.14426, 1.387921), tol = ci_tol, occurrence = 3, label = "FD D1.ys")
  expect_manual_row_approx(fd, "^\\s*LD\\.\\s+", c(-1.361881, 0.8980497, -1.52, 0.129, -3.122026, 0.3982639), tol = ci_tol, occurrence = 4, label = "FD LD.ys")
  expect_manual_row_approx(fd, "^\\s*L2D\\.\\s+", c(0.3212993, 0.4234835, 0.76, 0.448, -0.508713, 1.151312), tol = ci_tol, occurrence = 3, label = "FD L2D.ys")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(-0.0574197, 0.0323419, -1.78, 0.076, -0.1208088, 0.0059693), tol = ci_tol, occurrence = 4, label = "FD D1.yr1981")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(-0.0882952, 0.0580339, -1.52, 0.128, -0.2020395, 0.0254491), tol = ci_tol, occurrence = 5, label = "FD D1.yr1982")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(-0.1063153, 0.0934136, -1.14, 0.255, -0.2894026, 0.0767719), tol = ci_tol, occurrence = 6, label = "FD D1.yr1983")
  expect_manual_row_approx(fd, "^\\s*D1\\.\\s+", c(-0.1172108, 0.1150944, -1.02, 0.308, -0.3427917, 0.1083701), tol = ci_tol, occurrence = 7, label = "FD D1.yr1984")
  expect_manual_row_approx(fd, "^\\s*_cons\\s+", c(0.0161204, 0.025376, 0.64, 0.525, -0.0336155, 0.0658564), tol = ci_tol, label = "FD _cons")
  expect_manual_row_approx(fd, "^\\s*sigma_u\\s+", c(sigma_u_or), tol = 1e-4, label = "FD sigma_u")
  expect_manual_row_approx(fd, "^\\s*sigma_e\\s+", c(0.34152632), tol = 1e-4, label = "FD sigma_e")
  expect_manual_row_approx(fd, "^\\s*rho\\s+", c(rho_or), tol = 1e-4, label = "FD rho")
  expect_manual_output_match(fd, "Endogenous:\\s*L\\.n")
  expect_manual_output_match(fd, "Exogenous:\\s*L2\\.n w L\\.w k L\\.k L2\\.k ys L\\.ys L2\\.ys yr1981 yr1982 yr1983 yr1984")

  # Stored e() results for FD
  expect_manual_num_approx(res, "FD_N", 471, tol = 0)
  expect_manual_num_approx(res, "FD_NG", 140, tol = 0)
  expect_manual_num_approx(res, "FD_NCLUST", 140, tol = 0)
  expect_manual_num_approx(res, "FD_DFM", 14, tol = 0)
  expect_manual_num_approx(res, "FD_GMIN", 3, tol = 0)
  expect_manual_num_approx(res, "FD_GAVG", 3.4, tol = 0.05)
  expect_manual_num_approx(res, "FD_GMAX", 5, tol = 0)
  expect_manual_num_approx(res, "FD_CORR", corr_or, tol = 1e-4)
  expect_manual_num_approx(res, "FD_SIGMAU", sigma_u_or, tol = 1e-4)
  expect_manual_num_approx(res, "FD_SIGMAE", 0.34152632, tol = 1e-4)
  expect_manual_num_approx(res, "FD_RHO", rho_or, tol = 1e-4)
  expect_manual_num_approx(res, "FD_R2W", r2_w_or, tol = 1e-4)
  expect_manual_num_approx(res, "FD_R2B", r2_b_or, tol = 1e-4)
  expect_manual_num_approx(res, "FD_R2O", r2_o_or, tol = 1e-4)
  expect_manual_num_approx(res, "FD_CHI2", 259.49, tol = 1e-2)
  expect_identical(manual_tag(res, "FD_CMD"), "xtivreg")
  expect_identical(manual_tag(res, "FD_MODEL"), "fd")
  expect_identical(manual_tag(res, "FD_DEPVAR"), "D.n")
  expect_identical(manual_tag(res, "FD_IVAR"), "id")
  expect_identical(manual_tag(res, "FD_TVAR"), "year")
  expect_identical(manual_tag(res, "FD_VCE"), "robust")
  expect_identical(manual_tag(res, "FD_CLUSTVAR"), "id")
})
