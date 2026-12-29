# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — quadchk
# https://www.stata.com/manuals/xtquadchk.pdf
#
# Worked examples in `Remarks and examples`:
#   - Example 1a: `quad1.dta`, `xtprobit z x1-x6` (adaptive mvaghermite, 12 pts) + `quadchk`
#   - Example 1b: `quad1.dta`, `xtprobit z x1-x6, intmethod(ghermite) nolog` + `quadchk, nooutput`
#   - Example 2:  `quad1.dta`, `xtprobit z x1-x6, intmethod(ghermite) intpoints(120) nolog` + `quadchk, nooutput`
#   - Example 3:  `quad2.dta`, `xtprobit z x1-x6` (rho = 0.1) + `quadchk, nooutput`

test_that("quadchk: Example 1 adaptive mvaghermite and nonadaptive ghermite on quad1", {
  code <- c(
    'use "quad1.dta", clear',
    'display "EX1_XTSET_START"',
    "xtset id",
    'display "EX1_XTSET_END"',
    'display "EX1A_FIT_START"',
    "xtprobit z x1-x6",
    'display "EX1A_FIT_END"',
    'display "EX1A_N=" e(N)',
    'display "EX1A_NG=" e(N_g)',
    'display "EX1A_LL=" e(ll)',
    'display "EX1A_CHI2=" e(chi2)',
    'display "EX1A_P=" e(p)',
    'display "EX1A_NQ=" e(n_quad)',
    'display "EX1A_SIGMAU=" e(sigma_u)',
    'display "EX1A_RHO=" e(rho)',
    'display "EX1A_CHI2C=" e(chi2_c)',
    'display "EX1A_CHK_START"',
    "quadchk",
    'display "EX1A_CHK_END"',
    'display "EX1B_FIT_START"',
    "xtprobit z x1-x6, intmethod(ghermite) nolog",
    'display "EX1B_FIT_END"',
    'display "EX1B_LL=" e(ll)',
    'display "EX1B_CHI2=" e(chi2)',
    'display "EX1B_P=" e(p)',
    'display "EX1B_RHO=" e(rho)',
    'display "EX1B_CHK_START"',
    "quadchk, nooutput",
    'display "EX1B_CHK_END"'
  )

  res <- run_manual_example(code, data = "quad1")
  expect_identical(res$status, 0L, info = res$output)

  sec_xt <- manual_section(res, "EX1_XTSET_START", "EX1_XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+id\\s+\\(balanced\\)")

  # Example 1a: adaptive mvaghermite (12 points)
  sec_fit <- manual_section(res, "EX1A_FIT_START", "EX1A_FIT_END")
  expect_manual_row_approx(sec_fit, ".*Number of obs\\s*=\\s*", 6000, tol = 0, label = "ex1a N")
  expect_manual_row_approx(sec_fit, ".*Number of groups\\s*=\\s*", 300, tol = 0, label = "ex1a N_g")
  expect_manual_row_approx(sec_fit, ".*min\\s*=\\s*", 20, tol = 0, label = "ex1a min")
  expect_manual_row_approx(sec_fit, ".*avg\\s*=\\s*", 20.0, tol = 1e-4, label = "ex1a avg")
  expect_manual_row_approx(sec_fit, ".*max\\s*=\\s*", 20, tol = 0, label = "ex1a max")
  expect_manual_output_match(sec_fit, "Integration method:\\s+mvaghermite")
  expect_manual_row_approx(sec_fit, ".*Integration pts\\.\\s*=\\s*", 12, tol = 0, label = "ex1a pts")
  expect_manual_row_approx(sec_fit, ".*Wald chi2\\(6\\)\\s*=\\s*", 29.24, tol = 1e-2, label = "ex1a chi2")
  expect_manual_row_approx(sec_fit, "^\\s*Log likelihood\\s*=\\s*", -3347.1097, tol = 1e-3, label = "ex1a ll")
  expect_manual_row_approx(sec_fit, ".*Prob > chi2\\s*=\\s*", 0.0001, tol = 1e-3, label = "ex1a p")

  expect_manual_row_approx(sec_fit, "^\\s*x1\\s+(?:[|│]\\s*)?",      c(0.0043068, 0.0607058, 0.07, 0.943, -0.1146743, 0.1232879), tol = 1e-3, label = "ex1a x1")
  expect_manual_row_approx(sec_fit, "^\\s*x2\\s+(?:[|│]\\s*)?",      c(0.1000742, 0.066331,  1.51, 0.131, -0.0299323, 0.2300806), tol = 1e-3, label = "ex1a x2")
  expect_manual_row_approx(sec_fit, "^\\s*x3\\s+(?:[|│]\\s*)?",      c(0.1503539, 0.0662503, 2.27, 0.023,  0.0205057, 0.2802021), tol = 1e-3, label = "ex1a x3")
  expect_manual_row_approx(sec_fit, "^\\s*x4\\s+(?:[|│]\\s*)?",      c(0.123015,  0.0377089, 3.26, 0.001,  0.0491069, 0.196923),  tol = 1e-3, label = "ex1a x4")
  expect_manual_row_approx(sec_fit, "^\\s*x5\\s+(?:[|│]\\s*)?",      c(0.1342988, 0.0657222, 2.04, 0.041,  0.0054856, 0.263112),  tol = 1e-3, label = "ex1a x5")
  expect_manual_row_approx(sec_fit, "^\\s*x6\\s+(?:[|│]\\s*)?",      c(0.0879933, 0.0455753, 1.93, 0.054, -0.0013325, 0.1773192), tol = 1e-3, label = "ex1a x6")
  expect_manual_row_approx(sec_fit, "^\\s*_cons\\s+(?:[|│]\\s*)?",   c(0.0757067, 0.060359,  1.25, 0.210, -0.0425948, 0.1940083), tol = 1e-3, label = "ex1a _cons")
  expect_manual_row_approx(sec_fit, "^\\s*/lnsig2u\\s+(?:[|│]\\s*)?", c(-0.0329916, 0.1026847, -0.23425, 0.1682667), tol = 1e-3, label = "ex1a lnsig2u")
  expect_manual_row_approx(sec_fit, "^\\s*sigma_u\\s+(?:[|│]\\s*)?", c(0.9836395, 0.0505024, 0.889474, 1.087774),    tol = 1e-3, label = "ex1a sigma_u")
  expect_manual_row_approx(sec_fit, "^\\s*rho\\s+(?:[|│]\\s*)?",     c(0.4917528, 0.0256642, 0.4417038, 0.5419677),  tol = 1e-3, label = "ex1a rho")
  expect_manual_row_approx(sec_fit, "^\\s*LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*", 1582.67, tol = 1e-2, label = "ex1a LR chibar2")
  expect_manual_row_approx(sec_fit, ".*Prob >= chibar2\\s*=\\s*", 0.000, tol = 1e-3, label = "ex1a LR p")

  expect_manual_num_approx(res, "EX1A_N", 6000, tol = 0)
  expect_manual_num_approx(res, "EX1A_NG", 300, tol = 0)
  expect_manual_num_approx(res, "EX1A_LL", -3347.1097, tol = 1e-3)
  expect_manual_num_approx(res, "EX1A_CHI2", 29.24, tol = 1e-2)
  expect_manual_num_approx(res, "EX1A_P", 0.0001, tol = 1e-3)
  expect_manual_num_approx(res, "EX1A_NQ", 12, tol = 0)
  expect_manual_num_approx(res, "EX1A_SIGMAU", 0.9836395, tol = 1e-3)
  expect_manual_num_approx(res, "EX1A_RHO", 0.4917528, tol = 1e-3)
  expect_manual_num_approx(res, "EX1A_CHI2C", 1582.67, tol = 1e-2)

  # Example 1a: quadchk (default 8 and 16 points)
  sec_chk <- manual_section(res, "EX1A_CHK_START", "EX1A_CHK_END")
  expect_manual_output_match(sec_chk, "Refitting model intpoints\\(\\)\\s*=\\s*8")
  expect_manual_output_match(sec_chk, "Refitting model intpoints\\(\\)\\s*=\\s*16")
  expect_manual_output_match(sec_chk, "Quadrature check")
  expect_manual_output_match(sec_chk, "12 points\\s+8 points\\s+16 points")
  expect_manual_row_approx(sec_chk, "^\\s*Log\\s+", c(-3347.1097, -3347.1153, -3347.1099), tol = 1e-3, label = "ex1a chk ll")
  expect_manual_row_approx(sec_chk, "^\\s*likelihood\\s+", c(-0.00561484, -0.00014288), tol = 1e-4, label = "ex1a chk ll diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.0043068,  0.0043068,  0.00430541), tol = 1e-4, occurrence = 1, label = "ex1a chk x1")
  expect_manual_row_approx(sec_chk, "^\\s*x1\\s+", c(2.300e-12, -1.388e-06),               tol = 1e-6, label = "ex1a chk x1 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.10007418, 0.10007418, 0.10007431), tol = 1e-4, occurrence = 2, label = "ex1a chk x2")
  expect_manual_row_approx(sec_chk, "^\\s*x2\\s+", c(6.513e-13,  1.362e-07),              tol = 1e-6, label = "ex1a chk x2 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.15035391, 0.15035391, 0.15035406), tol = 1e-4, occurrence = 3, label = "ex1a chk x3")
  expect_manual_row_approx(sec_chk, "^\\s*x3\\s+", c(1.625e-12,  1.520e-07),              tol = 1e-6, label = "ex1a chk x3 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.12301495, 0.12301495, 0.12301506), tol = 1e-4, occurrence = 4, label = "ex1a chk x4")
  expect_manual_row_approx(sec_chk, "^\\s*x4\\s+", c(1.059e-12,  1.099e-07),              tol = 1e-6, label = "ex1a chk x4 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.13429881, 0.13429881, 0.13429896), tol = 1e-4, occurrence = 5, label = "ex1a chk x5")
  expect_manual_row_approx(sec_chk, "^\\s*x5\\s+", c(1.257e-12,  1.471e-07),              tol = 1e-6, label = "ex1a chk x5 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.08799332, 0.08799332, 0.08799346), tol = 1e-4, occurrence = 6, label = "ex1a chk x6")
  expect_manual_row_approx(sec_chk, "^\\s*x6\\s+", c(8.576e-13,  1.363e-07),              tol = 1e-6, label = "ex1a chk x6 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.07570675, 0.07570675, 0.07570423), tol = 1e-4, occurrence = 7, label = "ex1a chk _cons")
  expect_manual_row_approx(sec_chk, "^\\s*_cons\\s+", c(5.024e-12, -2.516e-06),           tol = 1e-6, label = "ex1a chk _cons diff")
  expect_manual_row_approx(sec_chk, "^\\s*/:\\s+", c(-0.03299164, -0.03299164, -0.03298184), tol = 1e-4, label = "ex1a chk lnsig2u")
  expect_manual_row_approx(sec_chk, "^\\s*lnsig2u\\s+", c(1.861e-11, 9.798e-06),          tol = 1e-5, label = "ex1a chk lnsig2u diff")
  expect_manual_text_match(sec_chk, "likelihood\\s+[^\\n]*Difference\\s*\\n\\s*1\\.678e-06\\s+4\\.269e-08\\s+Relative difference")
  expect_manual_text_match(sec_chk, "x1\\s+[^\\n]*Difference\\s*\\n\\s*5\\.340e-10\\s+-\\.00032222\\s+Relative difference")
  expect_manual_text_match(sec_chk, "lnsig2u\\s+[^\\n]*Difference\\s*\\n\\s*-5\\.640e-10\\s+-\\.00029699\\s+Relative difference")

  # Example 1b: nonadaptive ghermite (12 points)
  sec_fit_b <- manual_section(res, "EX1B_FIT_START", "EX1B_FIT_END")
  expect_manual_output_match(sec_fit_b, "Integration method:\\s+ghermite")
  expect_manual_row_approx(sec_fit_b, ".*Integration pts\\.\\s*=\\s*", 12, tol = 0, label = "ex1b pts")
  expect_manual_row_approx(sec_fit_b, ".*Wald chi2\\(6\\)\\s*=\\s*", 36.15, tol = 1e-2, label = "ex1b chi2")
  expect_manual_row_approx(sec_fit_b, "^\\s*Log likelihood\\s*=\\s*", -3349.6926, tol = 1e-3, label = "ex1b ll")
  expect_manual_row_approx(sec_fit_b, ".*Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-3, label = "ex1b p")
  expect_manual_row_approx(sec_fit_b, "^\\s*x1\\s+(?:[|│]\\s*)?",      c(0.1156763, 0.0554925, 2.08, 0.037,  0.0069131, 0.2244396), tol = 1e-3, label = "ex1b x1")
  expect_manual_row_approx(sec_fit_b, "^\\s*x2\\s+(?:[|│]\\s*)?",      c(0.1005555, 0.066227,  1.52, 0.129, -0.0292469, 0.230358),  tol = 1e-3, label = "ex1b x2")
  expect_manual_row_approx(sec_fit_b, "^\\s*x3\\s+(?:[|│]\\s*)?",      c(0.1542187, 0.0660852, 2.33, 0.020,  0.0246941, 0.2837433), tol = 1e-3, label = "ex1b x3")
  expect_manual_row_approx(sec_fit_b, "^\\s*x4\\s+(?:[|│]\\s*)?",      c(0.1257616, 0.0375776, 3.35, 0.001,  0.0521108, 0.1994123), tol = 1e-3, label = "ex1b x4")
  expect_manual_row_approx(sec_fit_b, "^\\s*x5\\s+(?:[|│]\\s*)?",      c(0.1366003, 0.0654696, 2.09, 0.037,  0.0082823, 0.2649182), tol = 1e-3, label = "ex1b x5")
  expect_manual_row_approx(sec_fit_b, "^\\s*x6\\s+(?:[|│]\\s*)?",      c(0.0870325, 0.0453489, 1.92, 0.055, -0.0018497, 0.1759147), tol = 1e-3, label = "ex1b x6")
  expect_manual_row_approx(sec_fit_b, "^\\s*_cons\\s+(?:[|│]\\s*)?",   c(0.1098393, 0.0500514, 2.19, 0.028,  0.0117404, 0.2079382), tol = 1e-3, label = "ex1b _cons")
  expect_manual_row_approx(sec_fit_b, "^\\s*/lnsig2u\\s+(?:[|│]\\s*)?", c(-0.0791821, 0.0971063, -0.2695071, 0.1111428), tol = 1e-3, label = "ex1b lnsig2u")
  expect_manual_row_approx(sec_fit_b, "^\\s*sigma_u\\s+(?:[|│]\\s*)?", c(0.9611824, 0.0466685, 0.8739313, 1.057145),    tol = 1e-3, label = "ex1b sigma_u")
  expect_manual_row_approx(sec_fit_b, "^\\s*rho\\s+(?:[|│]\\s*)?",     c(0.4802148, 0.0242386, 0.4330281, 0.5277571),   tol = 1e-3, label = "ex1b rho")
  expect_manual_row_approx(sec_fit_b, "^\\s*LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*", 1577.50, tol = 1e-2, label = "ex1b LR chibar2")
  expect_manual_num_approx(res, "EX1B_LL", -3349.6926, tol = 1e-3)
  expect_manual_num_approx(res, "EX1B_CHI2", 36.15, tol = 1e-2)
  expect_manual_num_approx(res, "EX1B_P", 0.0000, tol = 1e-3)
  expect_manual_num_approx(res, "EX1B_RHO", 0.4802148, tol = 1e-3)

  # Example 1b: quadchk, nooutput (large relative differences for ghermite)
  sec_chk_b <- manual_section(res, "EX1B_CHK_START", "EX1B_CHK_END")
  expect_manual_output_match(sec_chk_b, "Refitting model intpoints\\(\\)\\s*=\\s*8")
  expect_manual_output_match(sec_chk_b, "Refitting model intpoints\\(\\)\\s*=\\s*16")
  expect_manual_output_no_match(sec_chk_b, "Iteration\\s+0:")
  expect_manual_row_approx(sec_chk_b, "^\\s*Log\\s+", c(-3349.6926, -3354.6372, -3348.3881), tol = 1e-3, label = "ex1b chk ll")
  expect_manual_row_approx(sec_chk_b, "^\\s*likelihood\\s+", c(-4.9446636, 1.3045063), tol = 1e-3, label = "ex1b chk ll diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.11567633, 0.16153998, 0.07007833), tol = 1e-3, occurrence = 1, label = "ex1b chk x1")
  expect_manual_row_approx(sec_chk_b, "^\\s*x1\\s+", c(0.04586365, -0.045598),              tol = 1e-3, label = "ex1b chk x1 diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.10055552, 0.10317831, 0.09937417), tol = 1e-3, occurrence = 2, label = "ex1b chk x2")
  expect_manual_row_approx(sec_chk_b, "^\\s*x2\\s+", c(0.00262279, -0.00118135),            tol = 1e-3, label = "ex1b chk x2 diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.1542187,  0.15465369, 0.15150516), tol = 1e-3, occurrence = 3, label = "ex1b chk x3")
  expect_manual_row_approx(sec_chk_b, "^\\s*x3\\s+", c(0.00043499, -0.00271354),            tol = 1e-3, label = "ex1b chk x3 diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.12576159, 0.12880254, 0.1243974),  tol = 1e-3, occurrence = 4, label = "ex1b chk x4")
  expect_manual_row_approx(sec_chk_b, "^\\s*x4\\s+", c(0.00304096, -0.00136418),            tol = 1e-3, label = "ex1b chk x4 diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.13660028, 0.13475211, 0.13707075), tol = 1e-3, occurrence = 5, label = "ex1b chk x5")
  expect_manual_row_approx(sec_chk_b, "^\\s*x5\\s+", c(-0.00184817, 0.00047047),            tol = 1e-3, label = "ex1b chk x5 diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.08703252, 0.08568342, 0.08738135), tol = 1e-3, occurrence = 6, label = "ex1b chk x6")
  expect_manual_row_approx(sec_chk_b, "^\\s*x6\\s+", c(-0.0013491,  0.00034883),            tol = 1e-3, label = "ex1b chk x6 diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*z:\\s+", c(0.10983928, 0.11031299, 0.09654975), tol = 1e-3, occurrence = 7, label = "ex1b chk _cons")
  expect_manual_row_approx(sec_chk_b, "^\\s*_cons\\s+", c(0.00047371, -0.01328953),         tol = 1e-3, label = "ex1b chk _cons diff")
  expect_manual_row_approx(sec_chk_b, "^\\s*/:\\s+", c(-0.07918212, -0.18133821, -0.05815644), tol = 1e-3, label = "ex1b chk lnsig2u")
  expect_manual_row_approx(sec_chk_b, "^\\s*lnsig2u\\s+", c(-0.10215609, 0.02102568),       tol = 1e-3, label = "ex1b chk lnsig2u diff")
  # Nonadaptive 12-pt ghermite relative differences match Stata 19 within ~1.4e-5
  # (Dodo: x1 .39647458 -.39418712 [diff 8e-6], lnsig2u 1.2901545 -.26553239 [diff 1.4e-5]
  # due to O(1e-6) nonadaptive 12-pt GH optimization tolerance).
  x1_rel_m <- regmatches(
    sec_chk_b$output,
    regexec("x1\\s+[^\\n]*Difference\\s*\\n\\s*([-\\d.eE+]+)\\s+([-\\d.eE+]+)\\s+Relative difference", sec_chk_b$output, perl = TRUE)
  )[[1]]
  expect_equal(length(x1_rel_m), 3L, info = sec_chk_b$output)
  expect_equal(as.numeric(x1_rel_m[2:3]), c(0.39648262, -0.39418608), tolerance = 5e-5)
  ls_rel_m <- regmatches(
    sec_chk_b$output,
    regexec("lnsig2u\\s+[^\\n]*Difference\\s*\\n\\s*([-\\d.eE+]+)\\s+([-\\d.eE+]+)\\s+Relative difference", sec_chk_b$output, perl = TRUE)
  )[[1]]
  expect_equal(length(ls_rel_m), 3L, info = sec_chk_b$output)
  expect_equal(as.numeric(ls_rel_m[2:3]), c(1.2901408, -0.26553572), tolerance = 5e-5)
})

test_that("quadchk: Example 2 ghermite with intpoints(120) on quad1", {
  code <- c(
    'use "quad1.dta", clear',
    "xtset id",
    'display "EX2_FIT_START"',
    "xtprobit z x1-x6, intmethod(ghermite) intpoints(120) nolog",
    'display "EX2_FIT_END"',
    'display "EX2_LL=" e(ll)',
    'display "EX2_CHI2=" e(chi2)',
    'display "EX2_P=" e(p)',
    'display "EX2_NQ=" e(n_quad)',
    'display "EX2_RHO=" e(rho)',
    'display "EX2_CHK_START"',
    "quadchk, nooutput",
    'display "EX2_CHK_END"'
  )

  res <- run_manual_example(code, data = "quad1")
  expect_identical(res$status, 0L, info = res$output)

  sec_fit <- manual_section(res, "EX2_FIT_START", "EX2_FIT_END")
  expect_manual_output_match(sec_fit, "Integration method:\\s+ghermite")
  expect_manual_row_approx(sec_fit, ".*Integration pts\\.\\s*=\\s*", 120, tol = 0, label = "ex2 pts")
  expect_manual_row_approx(sec_fit, ".*Wald chi2\\(6\\)\\s*=\\s*", 29.24, tol = 1e-2, label = "ex2 chi2")
  expect_manual_row_approx(sec_fit, "^\\s*Log likelihood\\s*=\\s*", -3347.1099, tol = 1e-3, label = "ex2 ll")
  expect_manual_row_approx(sec_fit, ".*Prob > chi2\\s*=\\s*", 0.0001, tol = 1e-3, label = "ex2 p")
  expect_manual_row_approx(sec_fit, "^\\s*x1\\s+(?:[|│]\\s*)?",      c(0.0043059, 0.0607087, 0.07, 0.943, -0.114681,  0.1232929), tol = 1e-3, label = "ex2 x1")
  expect_manual_row_approx(sec_fit, "^\\s*x2\\s+(?:[|│]\\s*)?",      c(0.1000743, 0.0663311, 1.51, 0.131, -0.0299322, 0.2300808), tol = 1e-3, label = "ex2 x2")
  expect_manual_row_approx(sec_fit, "^\\s*x3\\s+(?:[|│]\\s*)?",      c(0.1503541, 0.0662503, 2.27, 0.023,  0.0205058, 0.2802023), tol = 1e-3, label = "ex2 x3")
  expect_manual_row_approx(sec_fit, "^\\s*x4\\s+(?:[|│]\\s*)?",      c(0.1230151, 0.0377089, 3.26, 0.001,  0.049107,  0.1969232), tol = 1e-3, label = "ex2 x4")
  expect_manual_row_approx(sec_fit, "^\\s*x5\\s+(?:[|│]\\s*)?",      c(0.134299,  0.0657223, 2.04, 0.041,  0.0054856, 0.2631123), tol = 1e-3, label = "ex2 x5")
  expect_manual_row_approx(sec_fit, "^\\s*x6\\s+(?:[|│]\\s*)?",      c(0.0879935, 0.0455753, 1.93, 0.054, -0.0013325, 0.1773194), tol = 1e-3, label = "ex2 x6")
  expect_manual_row_approx(sec_fit, "^\\s*_cons\\s+(?:[|│]\\s*)?",   c(0.0757054, 0.0603621, 1.25, 0.210, -0.0426021, 0.1940128), tol = 1e-3, label = "ex2 _cons")
  expect_manual_row_approx(sec_fit, "^\\s*/lnsig2u\\s+(?:[|│]\\s*)?", c(-0.0329832, 0.1026863, -0.2342446, 0.1682783), tol = 1e-3, label = "ex2 lnsig2u")
  expect_manual_row_approx(sec_fit, "^\\s*sigma_u\\s+(?:[|│]\\s*)?", c(0.9836437, 0.0505034, 0.8894764, 1.08778),     tol = 1e-3, label = "ex2 sigma_u")
  expect_manual_row_approx(sec_fit, "^\\s*rho\\s+(?:[|│]\\s*)?",     c(0.491755,  0.0256646, 0.4417052, 0.5419706),   tol = 1e-3, label = "ex2 rho")
  expect_manual_row_approx(sec_fit, "^\\s*LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*", 1582.67, tol = 1e-2, label = "ex2 LR chibar2")
  expect_manual_num_approx(res, "EX2_LL", -3347.1099, tol = 1e-3)
  expect_manual_num_approx(res, "EX2_NQ", 120, tol = 0)
  expect_manual_num_approx(res, "EX2_RHO", 0.491755, tol = 1e-3)

  sec_chk <- manual_section(res, "EX2_CHK_START", "EX2_CHK_END")
  expect_manual_output_match(sec_chk, "Refitting model intpoints\\(\\)\\s*=\\s*80")
  expect_manual_output_match(sec_chk, "Refitting model intpoints\\(\\)\\s*=\\s*160")
  expect_manual_output_match(sec_chk, "120 points\\s+80 points\\s+160 points")
  expect_manual_row_approx(sec_chk, "^\\s*Log\\s+", c(-3347.1099, -3347.1099, -3347.1099), tol = 1e-3, label = "ex2 chk ll")
  expect_manual_row_approx(sec_chk, "^\\s*likelihood\\s+", c(-0.00007138, 2.440e-07), tol = 1e-4, label = "ex2 chk ll diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.00430592, 0.00431318, 0.00430553), tol = 1e-4, occurrence = 1, label = "ex2 chk x1")
  expect_manual_row_approx(sec_chk, "^\\s*x1\\s+", c(7.259e-06, -3.871e-07),              tol = 1e-5, label = "ex2 chk x1 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.10007431, 0.10007415, 0.10007431), tol = 1e-4, occurrence = 2, label = "ex2 chk x2")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.15035406, 0.15035407, 0.15035406), tol = 1e-4, occurrence = 3, label = "ex2 chk x3")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.12301506, 0.12301512, 0.12301506), tol = 1e-4, occurrence = 4, label = "ex2 chk x4")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.13429895, 0.13429962, 0.13429896), tol = 1e-4, occurrence = 5, label = "ex2 chk x5")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.08799345, 0.08799334, 0.08799346), tol = 1e-4, occurrence = 6, label = "ex2 chk x6")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.07570536, 0.07570205, 0.07570442), tol = 1e-4, occurrence = 7, label = "ex2 chk _cons")
  expect_manual_row_approx(sec_chk, "^\\s*/:\\s+", c(-0.03298317, -0.03298909, -0.03298186), tol = 1e-4, label = "ex2 chk lnsig2u")
  expect_manual_row_approx(sec_chk, "^\\s*lnsig2u\\s+", c(-5.919e-06, 1.304e-06),         tol = 1e-5, label = "ex2 chk lnsig2u diff")
  expect_manual_text_match(sec_chk, "x1\\s+[^\\n]*Difference\\s*\\n\\s*\\.00168592\\s+-\\.00008991\\s+Relative difference")
})

test_that("quadchk: Example 3 adaptive mvaghermite on quad2 (rho = 0.1)", {
  code <- c(
    'use "quad2.dta", clear',
    'display "EX3_XTSET_START"',
    "xtset id",
    'display "EX3_XTSET_END"',
    'display "EX3_FIT_START"',
    "xtprobit z x1-x6",
    'display "EX3_FIT_END"',
    'display "EX3_N=" e(N)',
    'display "EX3_NG=" e(N_g)',
    'display "EX3_LL=" e(ll)',
    'display "EX3_CHI2=" e(chi2)',
    'display "EX3_P=" e(p)',
    'display "EX3_SIGMAU=" e(sigma_u)',
    'display "EX3_RHO=" e(rho)',
    'display "EX3_CHI2C=" e(chi2_c)',
    'display "EX3_CHK_START"',
    "quadchk, nooutput",
    'display "EX3_CHK_END"'
  )

  res <- run_manual_example(code, data = "quad2")
  expect_identical(res$status, 0L, info = res$output)

  sec_xt <- manual_section(res, "EX3_XTSET_START", "EX3_XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+id\\s+\\(balanced\\)")

  sec_fit <- manual_section(res, "EX3_FIT_START", "EX3_FIT_END")
  expect_manual_row_approx(sec_fit, ".*Number of obs\\s*=\\s*", 6000, tol = 0, label = "ex3 N")
  expect_manual_row_approx(sec_fit, ".*Number of groups\\s*=\\s*", 300, tol = 0, label = "ex3 N_g")
  expect_manual_output_match(sec_fit, "Integration method:\\s+mvaghermite")
  expect_manual_row_approx(sec_fit, ".*Integration pts\\.\\s*=\\s*", 12, tol = 0, label = "ex3 pts")
  expect_manual_row_approx(sec_fit, ".*Wald chi2\\(6\\)\\s*=\\s*", 39.43, tol = 1e-2, label = "ex3 chi2")
  expect_manual_row_approx(sec_fit, "^\\s*Log likelihood\\s*=\\s*", -4065.3144, tol = 1e-3, label = "ex3 ll")
  expect_manual_row_approx(sec_fit, ".*Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-3, label = "ex3 p")
  expect_manual_row_approx(sec_fit, "^\\s*x1\\s+(?:[|│]\\s*)?",      c(0.0246943, 0.025112,  0.98, 0.325, -0.0245243, 0.0739129), tol = 1e-3, label = "ex3 x1")
  expect_manual_row_approx(sec_fit, "^\\s*x2\\s+(?:[|│]\\s*)?",      c(0.1300123, 0.0587906, 2.21, 0.027,  0.0147847, 0.2452398), tol = 1e-3, label = "ex3 x2")
  expect_manual_row_approx(sec_fit, "^\\s*x3\\s+(?:[|│]\\s*)?",      c(0.1190409, 0.0579539, 2.05, 0.040,  0.0054533, 0.2326284), tol = 1e-3, label = "ex3 x3")
  expect_manual_row_approx(sec_fit, "^\\s*x4\\s+(?:[|│]\\s*)?",      c(0.139197,  0.0331817, 4.19, 0.000,  0.0741621, 0.2042319), tol = 1e-3, label = "ex3 x4")
  expect_manual_row_approx(sec_fit, "^\\s*x5\\s+(?:[|│]\\s*)?",      c(0.077364,  0.0578454, 1.34, 0.181, -0.036011,  0.1907389), tol = 1e-3, label = "ex3 x5")
  expect_manual_row_approx(sec_fit, "^\\s*x6\\s+(?:[|│]\\s*)?",      c(0.0862028, 0.0401185, 2.15, 0.032,  0.007572,  0.1648336), tol = 1e-3, label = "ex3 x6")
  expect_manual_row_approx(sec_fit, "^\\s*_cons\\s+(?:[|│]\\s*)?",   c(0.0922653, 0.0244392, 3.78, 0.000,  0.0443653, 0.1401652), tol = 1e-3, label = "ex3 _cons")
  expect_manual_row_approx(sec_fit, "^\\s*/lnsig2u\\s+(?:[|│]\\s*)?", c(-2.343939, 0.1575275, -2.652687, -2.035191), tol = 1e-3, label = "ex3 lnsig2u")
  expect_manual_row_approx(sec_fit, "^\\s*sigma_u\\s+(?:[|│]\\s*)?", c(0.3097563, 0.0243976, 0.2654461, 0.3614631), tol = 1e-3, label = "ex3 sigma_u")
  expect_manual_row_approx(sec_fit, "^\\s*rho\\s+(?:[|│]\\s*)?",     c(0.0875487, 0.0125839, 0.0658236, 0.1155574), tol = 1e-3, label = "ex3 rho")
  expect_manual_row_approx(sec_fit, "^\\s*LR test of rho=0:\\s*chibar2\\(01\\)\\s*=\\s*", 110.19, tol = 1e-2, label = "ex3 LR chibar2")
  expect_manual_num_approx(res, "EX3_LL", -4065.3144, tol = 1e-3)
  expect_manual_num_approx(res, "EX3_CHI2", 39.43, tol = 1e-2)
  expect_manual_num_approx(res, "EX3_SIGMAU", 0.3097563, tol = 1e-3)
  expect_manual_num_approx(res, "EX3_RHO", 0.0875487, tol = 1e-3)
  expect_manual_num_approx(res, "EX3_CHI2C", 110.19, tol = 1e-2)

  sec_chk <- manual_section(res, "EX3_CHK_START", "EX3_CHK_END")
  expect_manual_output_match(sec_chk, "Refitting model intpoints\\(\\)\\s*=\\s*8")
  expect_manual_output_match(sec_chk, "Refitting model intpoints\\(\\)\\s*=\\s*16")
  expect_manual_output_match(sec_chk, "12 points\\s+8 points\\s+16 points")
  expect_manual_row_approx(sec_chk, "^\\s*Log\\s+", c(-4065.3144, -4065.3144, -4065.3144), tol = 1e-3, label = "ex3 chk ll")
  expect_manual_row_approx(sec_chk, "^\\s*likelihood\\s+", c(-2.268e-08, 6.366e-12), tol = 1e-6, label = "ex3 chk ll diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.02469427, 0.02469427, 0.02469427), tol = 1e-4, occurrence = 1, label = "ex3 chk x1")
  expect_manual_row_approx(sec_chk, "^\\s*x1\\s+", c(-7.290e-12, -8.007e-12),             tol = 1e-8, label = "ex3 chk x1 diff")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.13001229, 0.13001229, 0.13001229), tol = 1e-4, occurrence = 2, label = "ex3 chk x2")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.11904089, 0.11904089, 0.11904089), tol = 1e-4, occurrence = 3, label = "ex3 chk x3")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.13919697, 0.13919697, 0.13919697), tol = 1e-4, occurrence = 4, label = "ex3 chk x4")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.07736398, 0.07736398, 0.07736398), tol = 1e-4, occurrence = 5, label = "ex3 chk x5")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.08620282, 0.08620282, 0.08620282), tol = 1e-4, occurrence = 6, label = "ex3 chk x6")
  expect_manual_row_approx(sec_chk, "^\\s*z:\\s+", c(0.09226527, 0.09226527, 0.09226527), tol = 1e-4, occurrence = 7, label = "ex3 chk _cons")
  expect_manual_row_approx(sec_chk, "^\\s*/:\\s+", c(-2.3439389, -2.3439389, -2.3439389), tol = 1e-4, label = "ex3 chk lnsig2u")
  expect_manual_row_approx(sec_chk, "^\\s*lnsig2u\\s+", c(-5.892e-09, -2.172e-10),        tol = 1e-6, label = "ex3 chk lnsig2u diff")
})
