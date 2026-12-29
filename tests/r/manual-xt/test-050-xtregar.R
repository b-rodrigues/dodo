# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtregar
# https://www.stata.com/manuals/xtxtregar.pdf
#
# Worked examples in Remarks and examples (all use grunfeld.dta):
#   Example 1: Fixed-effects model (xtset; xtregar ..., fe; xtregar ..., fe rhotype(tscorr))
#   Example 2: Using xtset (xtset, clear -> r(459); quarterly t2 gives identical FE results)
#   Example 3: Testing for autocorrelation (xtregar ... if year !=1943 & year !=1944, fe lbi)
#   Example 4: Random-effects model (xtregar ... if year !=1943 & year !=1944, re lbi)
#
# No graphs appear in this manual entry.

test_that("xtregar: manual example 1 fixed-effects AR(1) model with dw and tscorr", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      'display "===XTSET_START==="',
      "xtset",
      'display "===XTSET_END==="',
      'display "===DW_START==="',
      "xtregar invest mvalue kstock, fe",
      'display "E_CMD=" e(cmd)',
      'display "E_MODEL=" e(model)',
      'display "E_RHOTYPE=" e(rhotype)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_DFA=" e(df_a)',
      'display "E_TCON=" e(Tcon)',
      'display "E_R2W=" e(r2_w)',
      'display "E_R2B=" e(r2_b)',
      'display "E_R2O=" e(r2_o)',
      'display "E_F=" e(F)',
      'display "E_FF=" e(F_f)',
      'display "E_CORR=" e(corr)',
      'display "E_RHOAR=" e(rho_ar)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHOFOV=" e(rho_fov)',
      'display "===DW_END==="',
      'display "===TSCORR_START==="',
      "xtregar invest mvalue kstock, fe rhotype(tscorr)",
      'display "E_RHOTYPE=" e(rhotype)',
      'display "E_F=" e(F)',
      'display "E_FF=" e(F_f)',
      'display "E_CORR=" e(corr)',
      'display "E_RHOAR=" e(rho_ar)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHOFOV=" e(rho_fov)',
      'display "===TSCORR_END==="'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  xs <- manual_section(res, "===XTSET_START===", "===XTSET_END===")
  expect_manual_output_match(xs, "Panel variable:\\s*company \\(strongly balanced\\)")
  expect_manual_output_match(xs, "Time variable:\\s*year, 1935 to 1954")
  expect_manual_output_match(xs, "Delta:\\s*1 year")

  dw <- manual_section(res, "===DW_START===", "===DW_END===")
  expect_manual_output_match(dw, "FE \\(within\\) regression with AR\\(1\\) disturbances")
  expect_manual_output_match(dw, "Number of obs\\s*=\\s*190")
  expect_manual_output_match(dw, "Group variable:\\s*company")
  expect_manual_output_match(dw, "Number of groups\\s*=\\s*10")
  expect_manual_output_match(dw, "Within\\s*=\\s*0\\.5927")
  expect_manual_output_match(dw, "Between\\s*=\\s*0\\.7989")
  expect_manual_output_match(dw, "Overall\\s*=\\s*0\\.7904")
  expect_manual_output_match(dw, "min\\s*=\\s*19")
  expect_manual_output_match(dw, "avg\\s*=\\s*19\\.0")
  expect_manual_output_match(dw, "max\\s*=\\s*19")
  expect_manual_output_match(dw, "F\\(2,\\s*178\\)\\s*=\\s*129\\.49")
  expect_manual_output_match(dw, "corr\\(u_i, Xb\\)\\s*=\\s*-0\\.0454")
  expect_manual_output_match(dw, "Prob > F\\s*=\\s*0\\.0000")

  tol_c <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_cons <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(dw, "^\\s*mvalue\\s+", c(0.0949999, 0.0091377, 10.40, 0.000, 0.0769677, 0.113032), tol = tol_c, label = "dw mvalue")
  expect_manual_row_approx(dw, "^\\s*kstock\\s+", c(0.350161, 0.0293747, 11.92, 0.000, 0.2921935, 0.4081286), tol = tol_c, label = "dw kstock")
  expect_manual_row_approx(dw, "^\\s*_cons\\s+", c(-63.22022, 5.648271, -11.19, 0.000, -74.36641, -52.07402), tol = tol_cons, label = "dw _cons")
  expect_manual_row_approx(dw, "^\\s*rho_ar\\s+", 0.67210608, tol = 1e-5, label = "dw rho_ar")
  expect_manual_row_approx(dw, "^\\s*sigma_u\\s+", 91.507609, tol = 1e-3, label = "dw sigma_u")
  expect_manual_row_approx(dw, "^\\s*sigma_e\\s+", 40.992469, tol = 1e-3, label = "dw sigma_e")
  expect_manual_row_approx(dw, "^\\s*rho_fov\\s+", 0.8328647, tol = 1e-5, label = "dw rho_fov")
  expect_manual_output_match(dw, "F test that all u_i=0:\\s*F\\(9,\\s*178\\)\\s*=\\s*11\\.53\\s+Prob > F\\s*=\\s*0\\.0000")

  expect_identical(manual_tag(dw, "E_CMD"), "xtregar")
  expect_identical(manual_tag(dw, "E_MODEL"), "fe")
  expect_identical(manual_tag(dw, "E_RHOTYPE"), "dw")
  expect_manual_num_approx(dw, "E_N", 190, tol = 0)
  expect_manual_num_approx(dw, "E_NG", 10, tol = 0)
  expect_manual_num_approx(dw, "E_DFM", 2, tol = 0)
  expect_manual_num_approx(dw, "E_DFR", 178, tol = 0)
  expect_manual_num_approx(dw, "E_DFA", 9, tol = 0)
  expect_manual_num_approx(dw, "E_TCON", 1, tol = 0)
  expect_manual_num_approx(dw, "E_R2W", 0.5927, tol = 1e-4)
  expect_manual_num_approx(dw, "E_R2B", 0.7989, tol = 1e-4)
  expect_manual_num_approx(dw, "E_R2O", 0.7904, tol = 1e-4)
  expect_manual_num_approx(dw, "E_F", 129.49, tol = 1e-2)
  expect_manual_num_approx(dw, "E_FF", 11.53, tol = 1e-2)
  expect_manual_num_approx(dw, "E_CORR", -0.0454, tol = 1e-4)
  expect_manual_num_approx(dw, "E_RHOAR", 0.67210608, tol = 1e-5)
  expect_manual_num_approx(dw, "E_SIGMAU", 91.507609, tol = 1e-3)
  expect_manual_num_approx(dw, "E_SIGMAE", 40.992469, tol = 1e-3)
  expect_manual_num_approx(dw, "E_RHOFOV", 0.8328647, tol = 1e-5)

  tc <- manual_section(res, "===TSCORR_START===", "===TSCORR_END===")
  expect_manual_output_match(tc, "Within\\s*=\\s*0\\.6583")
  expect_manual_output_match(tc, "Between\\s*=\\s*0\\.8024")
  expect_manual_output_match(tc, "Overall\\s*=\\s*0\\.7933")
  expect_manual_output_match(tc, "F\\(2,\\s*178\\)\\s*=\\s*171\\.47")
  expect_manual_output_match(tc, "corr\\(u_i, Xb\\)\\s*=\\s*-0\\.0709")
  expect_manual_row_approx(tc, "^\\s*mvalue\\s+", c(0.0978364, 0.0096786, 10.11, 0.000, 0.0787369, 0.1169359), tol = tol_c, label = "tscorr mvalue")
  expect_manual_row_approx(tc, "^\\s*kstock\\s+", c(0.346097, 0.0242248, 14.29, 0.000, 0.2982922, 0.3939018), tol = tol_c, label = "tscorr kstock")
  expect_manual_row_approx(tc, "^\\s*_cons\\s+", c(-61.84403, 6.621354, -9.34, 0.000, -74.91049, -48.77758), tol = tol_cons, label = "tscorr _cons")
  expect_manual_row_approx(tc, "^\\s*rho_ar\\s+", 0.54131231, tol = 1e-5, label = "tscorr rho_ar")
  expect_manual_row_approx(tc, "^\\s*sigma_u\\s+", 90.893572, tol = 1e-3, label = "tscorr sigma_u")
  expect_manual_row_approx(tc, "^\\s*sigma_e\\s+", 41.592151, tol = 1e-3, label = "tscorr sigma_e")
  expect_manual_row_approx(tc, "^\\s*rho_fov\\s+", 0.82686297, tol = 1e-5, label = "tscorr rho_fov")
  expect_manual_output_match(tc, "F test that all u_i=0:\\s*F\\(9,\\s*178\\)\\s*=\\s*19\\.73\\s+Prob > F\\s*=\\s*0\\.0000")

  expect_identical(manual_tag(tc, "E_RHOTYPE"), "tscorr")
  expect_manual_num_approx(tc, "E_F", 171.47, tol = 1e-2)
  expect_manual_num_approx(tc, "E_FF", 19.73, tol = 1e-2)
  expect_manual_num_approx(tc, "E_CORR", -0.0709, tol = 1e-4)
  expect_manual_num_approx(tc, "E_RHOAR", 0.54131231, tol = 1e-5)
  expect_manual_num_approx(tc, "E_SIGMAU", 90.893572, tol = 1e-3)
  expect_manual_num_approx(tc, "E_SIGMAE", 41.592151, tol = 1e-3)
  expect_manual_num_approx(tc, "E_RHOFOV", 0.82686297, tol = 1e-5)
})

test_that("xtregar: manual example 2 requires xtset and matches under quarterly time variable", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtset, clear",
      'display "===ERR_START==="',
      "capture noisily xtregar invest mvalue kstock, fe",
      'display "ERR_RC=" _rc',
      'display "===ERR_END==="',
      "generate t = year - 1934",
      "generate t2 = tq(1934q4) + t",
      "format t2 %tq",
      'display "===LIST_START==="',
      "list year t2 in 1/5",
      'display "===LIST_END==="',
      'display "===XTSET2_START==="',
      "xtset company t2",
      'display "===XTSET2_END==="',
      'display "===QTR_START==="',
      "xtregar invest mvalue kstock, fe",
      'display "===QTR_END==="'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  err <- manual_section(res, "===ERR_START===", "===ERR_END===")
  expect_manual_output_match(err, "must specify panelvar and timevar; use xtset")
  expect_manual_num_approx(err, "ERR_RC", 459, tol = 0)

  lst <- manual_section(res, "===LIST_START===", "===LIST_END===")
  expect_manual_output_match(lst, "1\\.\\s+1935\\s+1935q1")
  expect_manual_output_match(lst, "2\\.\\s+1936\\s+1935q2")
  expect_manual_output_match(lst, "3\\.\\s+1937\\s+1935q3")
  expect_manual_output_match(lst, "4\\.\\s+1938\\s+1935q4")
  expect_manual_output_match(lst, "5\\.\\s+1939\\s+1936q1")

  xs2 <- manual_section(res, "===XTSET2_START===", "===XTSET2_END===")
  expect_manual_output_match(xs2, "Panel variable:\\s*company \\(strongly balanced\\)")
  expect_manual_output_match(xs2, "Time variable:\\s*t2, 1935q1 to 1939q4")
  expect_manual_output_match(xs2, "Delta:\\s*1 quarter")

  qtr <- manual_section(res, "===QTR_START===", "===QTR_END===")
  expect_manual_output_match(qtr, "Number of obs\\s*=\\s*190")
  expect_manual_output_match(qtr, "Within\\s*=\\s*0\\.5927")
  expect_manual_output_match(qtr, "Between\\s*=\\s*0\\.7989")
  expect_manual_output_match(qtr, "Overall\\s*=\\s*0\\.7904")
  expect_manual_output_match(qtr, "F\\(2,\\s*178\\)\\s*=\\s*129\\.49")
  expect_manual_output_match(qtr, "corr\\(u_i, Xb\\)\\s*=\\s*-0\\.0454")
  tol_c <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_cons <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(qtr, "^\\s*mvalue\\s+", c(0.0949999, 0.0091377, 10.40, 0.000, 0.0769677, 0.113032), tol = tol_c, label = "qtr mvalue")
  expect_manual_row_approx(qtr, "^\\s*kstock\\s+", c(0.350161, 0.0293747, 11.92, 0.000, 0.2921935, 0.4081286), tol = tol_c, label = "qtr kstock")
  expect_manual_row_approx(qtr, "^\\s*_cons\\s+", c(-63.22022, 5.648271, -11.19, 0.000, -74.36641, -52.07402), tol = tol_cons, label = "qtr _cons")
  expect_manual_row_approx(qtr, "^\\s*rho_ar\\s+", 0.67210608, tol = 1e-5, label = "qtr rho_ar")
  expect_manual_row_approx(qtr, "^\\s*sigma_u\\s+", 91.507609, tol = 1e-3, label = "qtr sigma_u")
  expect_manual_row_approx(qtr, "^\\s*sigma_e\\s+", 40.992469, tol = 1e-3, label = "qtr sigma_e")
  expect_manual_row_approx(qtr, "^\\s*rho_fov\\s+", 0.8328647, tol = 1e-5, label = "qtr rho_fov")
  expect_manual_output_match(qtr, "F test that all u_i=0:\\s*F\\(9,\\s*178\\)\\s*=\\s*11\\.53\\s+Prob > F\\s*=\\s*0\\.0000")
})

test_that("xtregar: manual example 3 testing for autocorrelation (FE with lbi)", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtregar invest mvalue kstock if year !=1943 & year !=1944, fe lbi",
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_F=" e(F)',
      'display "E_FF=" e(F_f)',
      'display "E_CORR=" e(corr)',
      'display "E_RHOAR=" e(rho_ar)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHOFOV=" e(rho_fov)',
      'display "E_D1=" e(d1)',
      'display "E_LBI=" e(LBI)',
      'display "E_DW=" e(dw)'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "FE \\(within\\) regression with AR\\(1\\) disturbances")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*170")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*10")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.5907")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.7938")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.7879")
  expect_manual_output_match(res, "min\\s*=\\s*17")
  expect_manual_output_match(res, "avg\\s*=\\s*17\\.0")
  expect_manual_output_match(res, "max\\s*=\\s*17")
  expect_manual_output_match(res, "F\\(2,\\s*158\\)\\s*=\\s*114\\.00")
  expect_manual_output_match(res, "corr\\(u_i, Xb\\)\\s*=\\s*-0\\.0339")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")

  tol_c <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_cons <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(res, "^\\s*mvalue\\s+", c(0.0922066, 0.0090362, 10.20, 0.000, 0.0743593, 0.1100539), tol = tol_c, label = "lbi fe mvalue")
  expect_manual_row_approx(res, "^\\s*kstock\\s+", c(0.3509339, 0.0320278, 10.96, 0.000, 0.287676, 0.4141919), tol = tol_c, label = "lbi fe kstock")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-61.69045, 6.192364, -9.96, 0.000, -73.92094, -49.45996), tol = tol_cons, label = "lbi fe _cons")

  expect_manual_row_approx(res, "^\\s*rho_ar\\s+", 0.67483913, tol = 1e-5, label = "lbi fe rho_ar")
  expect_manual_row_approx(res, "^\\s*sigma_u\\s+", 94.568243, tol = 1e-3, label = "lbi fe sigma_u")
  expect_manual_row_approx(res, "^\\s*sigma_e\\s+", 42.600124, tol = 1e-3, label = "lbi fe sigma_e")
  expect_manual_row_approx(res, "^\\s*rho_fov\\s+", 0.83130847, tol = 1e-5, label = "lbi fe rho_fov")
  expect_manual_output_match(res, "F test that all u_i=0:\\s*F\\(9,\\s*158\\)\\s*=\\s*10\\.66\\s+Prob > F\\s*=\\s*0\\.0000")
  # Exact R double-precision calculation on grunfeld (without 1943-1944) yields d1 = 0.705788941975 (diff 1.8e-8 vs Stata .70578896)
  expect_manual_output_match(res, "Modified Bhargava et al\\. Durbin-\\s*Watson\\s*=\\s*\\.7057889[46]")
  expect_manual_output_match(res, "Baltagi-\\s*Wu LBI\\s*=\\s*1\\.0218978")

  expect_manual_num_approx(res, "E_N", 170, tol = 0)
  expect_manual_num_approx(res, "E_NG", 10, tol = 0)
  expect_manual_num_approx(res, "E_F", 114.00, tol = 1e-2)
  expect_manual_num_approx(res, "E_FF", 10.66, tol = 1e-2)
  expect_manual_num_approx(res, "E_CORR", -0.0339, tol = 1e-4)
  expect_manual_num_approx(res, "E_RHOAR", 0.67483913, tol = 1e-5)
  expect_manual_num_approx(res, "E_SIGMAU", 94.568243, tol = 1e-3)
  expect_manual_num_approx(res, "E_SIGMAE", 42.600124, tol = 1e-3)
  expect_manual_num_approx(res, "E_RHOFOV", 0.83130847, tol = 1e-5)
  expect_manual_num_approx(res, "E_D1", 0.70578896, tol = 1e-5)
  expect_manual_num_approx(res, "E_LBI", 1.0218978, tol = 1e-5)
  expect_identical(manual_tag(res, "E_DW"), "lbi")
})

test_that("xtregar: manual example 4 random-effects AR(1) GLS model with lbi", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtregar invest mvalue kstock if year !=1943 & year !=1944, re lbi",
      'display "E_MODEL=" e(model)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2W=" e(r2_w)',
      'display "E_R2B=" e(r2_b)',
      'display "E_R2O=" e(r2_o)',
      'display "E_RHOAR=" e(rho_ar)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHOFOV=" e(rho_fov)',
      'display "E_THTAMIN=" e(thta_min)',
      'display "E_THTAMAX=" e(thta_max)',
      'display "E_D1=" e(d1)',
      'display "E_LBI=" e(LBI)',
      'display "E_DW=" e(dw)'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "RE GLS regression with AR\\(1\\) disturbances")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*180")
  expect_manual_output_match(res, "Group variable:\\s*company")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*10")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.7718")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.8036")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.7956")
  expect_manual_output_match(res, "min\\s*=\\s*18")
  expect_manual_output_match(res, "avg\\s*=\\s*18\\.0")
  expect_manual_output_match(res, "max\\s*=\\s*18")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s*=\\s*335\\.41")
  expect_manual_output_match(res, "corr\\(u_i, Xb\\)\\s*=\\s*0 \\(assumed\\)")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")

  tol_c <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_cons <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(res, "^\\s*mvalue\\s+", c(0.0948541, 0.0085443, 11.10, 0.000, 0.0781075, 0.1116007), tol = tol_c, label = "re mvalue")
  expect_manual_row_approx(res, "^\\s*kstock\\s+", c(0.322599, 0.0271626, 11.88, 0.000, 0.2693613, 0.3758368), tol = tol_c, label = "re kstock")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-44.82233, 27.24889, -1.64, 0.100, -98.22918, 8.584515), tol = tol_cons, label = "re _cons")

  expect_manual_row_approx(res, "^\\s*rho_ar\\s+", 0.67483913, tol = 1e-5, label = "re rho_ar")
  expect_manual_row_approx(res, "^\\s*sigma_u\\s+", 74.332091, tol = 1e-3, label = "re sigma_u")
  expect_manual_row_approx(res, "^\\s*sigma_e\\s+", 43.199999, tol = 1e-3, label = "re sigma_e")
  expect_manual_row_approx(res, "^\\s*rho_fov\\s+", 0.74751539, tol = 1e-5, label = "re rho_fov")
  expect_manual_row_approx(res, "^\\s*theta\\s+", 0.65649837, tol = 1e-5, label = "re theta")
  # Exact R double-precision calculation on grunfeld (without 1943-1944) yields d1 = 0.705788941975 (diff 1.8e-8 vs Stata .70578896)
  expect_manual_output_match(res, "Modified Bhargava et al\\. Durbin-\\s*Watson\\s*=\\s*\\.7057889[46]")
  expect_manual_output_match(res, "Baltagi-\\s*Wu LBI\\s*=\\s*1\\.0218978")

  expect_identical(manual_tag(res, "E_MODEL"), "re")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_manual_num_approx(res, "E_N", 180, tol = 0)
  expect_manual_num_approx(res, "E_NG", 10, tol = 0)
  expect_manual_num_approx(res, "E_CHI2", 335.41, tol = 1e-2)
  expect_manual_num_approx(res, "E_R2W", 0.7718, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2B", 0.8036, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2O", 0.7956, tol = 1e-4)
  expect_manual_num_approx(res, "E_RHOAR", 0.67483913, tol = 1e-5)
  expect_manual_num_approx(res, "E_SIGMAU", 74.332091, tol = 1e-3)
  expect_manual_num_approx(res, "E_SIGMAE", 43.199999, tol = 1e-3)
  expect_manual_num_approx(res, "E_RHOFOV", 0.74751539, tol = 1e-5)
  expect_manual_num_approx(res, "E_THTAMIN", 0.65649837, tol = 1e-5)
  expect_manual_num_approx(res, "E_THTAMAX", 0.65649837, tol = 1e-5)
  expect_manual_num_approx(res, "E_D1", 0.70578896, tol = 1e-5)
  expect_manual_num_approx(res, "E_LBI", 1.0218978, tol = 1e-5)
  expect_identical(manual_tag(res, "E_DW"), "lbi")
})
