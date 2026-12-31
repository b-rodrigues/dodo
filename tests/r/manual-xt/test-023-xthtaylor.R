# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xthtaylor
# https://www.stata.com/manuals/xtxthtaylor.pdf
#
# Example 1 (psidextract.dta, 4,165 obs, 595 panels, T = 7):
#   use https://www.stata-press.com/data/r19/psidextract
#   xtsum exp exp2 wks ms union
#   correlate fem blk occ south smsa ind ed
#   xthtaylor lwage occ south smsa ind exp exp2 wks ms union fem blk ed, ///
#       endog(exp exp2 wks ms union ed)
#   xthtaylor lwage occ south smsa ind exp exp2 wks ms union fem blk ed, ///
#       endog(exp exp2 wks ms union ed) amacurdy
#
# Technical note (xthtaylor1.dta, 10,000 obs, 1,000 panels, T = 10):
#   use https://www.stata-press.com/data/r19/xthtaylor1
#   correlate ui z1 z2 x1a x1b x2 eit
#   xthtaylor yit x1a x1b x2 z1 z2, endog(x2 z2)
#
# Example 2 (xthtaylor2.dta, 10,000 obs full sample; 8,000 obs if t < 9):
#   use https://www.stata-press.com/data/r19/xthtaylor2
#   xthtaylor yit x1a x1b x1c x2 z1 z2, endog(x2 z2)
#   xthtaylor yit x1a x1b x1c x2 z1 z2 if t<9, endog(x2 z2)
#   xthtaylor yit x1a x1b x1c x2 z1 z2 if t<9, endog(x2 z2) constant(z1 z2)  // r(198)
#   (prose notes varying() performs the symmetric check)

test_that("xthtaylor: manual example 1 PSID Hausman-Taylor and Amemiya-MaCurdy", {
  res <- run_manual_example(
    c(
      'use "psidextract.dta", clear',
      'display "XTSUM_START"',
      "xtsum exp exp2 wks ms union",
      'display "XTSUM_END"',
      'display "CORR_START"',
      "correlate fem blk occ south smsa ind ed",
      'display "CORR_END"',
      'display "HT_START"',
      "xthtaylor lwage occ south smsa ind exp exp2 wks ms union fem blk ed, endog(exp exp2 wks ms union ed)",
      'display "HT_END"',
      'display "HT_N=" e(N)',
      'display "HT_NG=" e(N_g)',
      'display "HT_DFM=" e(df_m)',
      'display "HT_GMIN=" e(g_min)',
      'display "HT_GAVG=" e(g_avg)',
      'display "HT_GMAX=" e(g_max)',
      'display "HT_TCON=" e(Tcon)',
      'display "HT_TBAR=" e(Tbar)',
      'display "HT_SIGMAU=" e(sigma_u)',
      'display "HT_SIGMAE=" e(sigma_e)',
      'display "HT_RHO=" e(rho)',
      'display "HT_CHI2=" e(chi2)',
      'display "HT_RANK=" e(rank)',
      'display "HT_CMD=" e(cmd)',
      'display "HT_DEP=" e(depvar)',
      'display "HT_IVAR=" e(ivar)',
      'display "HT_TITLE=" e(title)',
      'display "HT_CHI2TYPE=" e(chi2type)',
      'display "HT_TVEXOG=" e(TVexogenous)',
      'display "HT_TVENDOG=" e(TVendogenous)',
      'display "HT_TIEXOG=" e(TIexogenous)',
      'display "HT_TIENDOG=" e(TIendogenous)',
      'display "AM_START"',
      "xthtaylor lwage occ south smsa ind exp exp2 wks ms union fem blk ed, endog(exp exp2 wks ms union ed) amacurdy",
      'display "AM_END"',
      'display "AM_N=" e(N)',
      'display "AM_NG=" e(N_g)',
      'display "AM_DFM=" e(df_m)',
      'display "AM_SIGMAU=" e(sigma_u)',
      'display "AM_SIGMAE=" e(sigma_e)',
      'display "AM_RHO=" e(rho)',
      'display "AM_CHI2=" e(chi2)',
      'display "AM_TITLE=" e(title)',
      'display "AM_TVAR=" e(tvar)',
      'display "AM_CMD=" e(cmd)'
    ),
    data = "psidextract"
  )

  expect_identical(res$status, 0L, info = res$output)

  # xtsum checks
  xs <- manual_section(res, "XTSUM_START", "XTSUM_END")
  expect_manual_row_approx(xs, "^\\s*exp\\s+overall\\s+", c(19.85378, 10.96637, 1, 51, 4165), tol = 1e-4, label = "xtsum exp overall")
  expect_manual_row_approx(xs, "^\\s*between\\s+", c(10.79018, 4, 48, 595), tol = 1e-4, occurrence = 1, label = "xtsum exp between")
  expect_manual_row_approx(xs, "^\\s*within\\s+", c(2.00024, 16.85378, 22.85378, 7), tol = 1e-4, occurrence = 1, label = "xtsum exp within")

  expect_manual_row_approx(xs, "^\\s*exp2\\s+overall\\s+", c(514.405, 496.9962, 1, 2601, 4165), tol = 1e-3, label = "xtsum exp2 overall")
  expect_manual_row_approx(xs, "^\\s*between\\s+", c(489.0495, 20, 2308, 595), tol = 1e-3, occurrence = 2, label = "xtsum exp2 between")
  expect_manual_row_approx(xs, "^\\s*within\\s+", c(90.44581, 231.405, 807.405, 7), tol = 1e-3, occurrence = 2, label = "xtsum exp2 within")

  expect_manual_row_approx(xs, "^\\s*wks\\s+overall\\s+", c(46.81152, 5.129098, 5, 52, 4165), tol = 1e-4, label = "xtsum wks overall")
  expect_manual_row_approx(xs, "^\\s*between\\s+", c(3.284016, 31.57143, 51.57143, 595), tol = 1e-4, occurrence = 3, label = "xtsum wks between")
  expect_manual_row_approx(xs, "^\\s*within\\s+", c(3.941881, 12.2401, 63.66867, 7), tol = 1e-4, occurrence = 3, label = "xtsum wks within")

  expect_manual_row_approx(xs, "^\\s*ms\\s+overall\\s+", c(0.8144058, 0.3888256, 0, 1, 4165), tol = 1e-4, label = "xtsum ms overall")
  expect_manual_row_approx(xs, "^\\s*between\\s+", c(0.3686109, 0, 1, 595), tol = 1e-4, occurrence = 4, label = "xtsum ms between")
  expect_manual_row_approx(xs, "^\\s*within\\s+", c(0.1245274, -0.0427371, 1.671549, 7), tol = 1e-4, occurrence = 4, label = "xtsum ms within")

  expect_manual_row_approx(xs, "^\\s*union\\s+overall\\s+", c(0.3639856, 0.4812023, 0, 1, 4165), tol = 1e-4, label = "xtsum union overall")
  expect_manual_row_approx(xs, "^\\s*between\\s+", c(0.4543848, 0, 1, 595), tol = 1e-4, occurrence = 5, label = "xtsum union between")
  expect_manual_row_approx(xs, "^\\s*within\\s+", c(0.1593351, -0.4931573, 1.221128, 7), tol = 1e-4, occurrence = 5, label = "xtsum union within")

  # correlate checks
  cr <- manual_section(res, "CORR_START", "CORR_END")
  expect_manual_output_match(cr, "\\(obs=4,165\\)")
  expect_manual_row_approx(cr, "^\\s*fem\\s+", c(1.0000), tol = 1e-4, label = "corr fem")
  expect_manual_row_approx(cr, "^\\s*blk\\s+", c(0.2086, 1.0000), tol = 1e-4, label = "corr blk")
  expect_manual_row_approx(cr, "^\\s*occ\\s+", c(-0.0847, 0.0837, 1.0000), tol = 1e-4, label = "corr occ")
  expect_manual_row_approx(cr, "^\\s*south\\s+", c(0.0516, 0.1218, 0.0413, 1.0000), tol = 1e-4, label = "corr south")
  expect_manual_row_approx(cr, "^\\s*smsa\\s+", c(0.1044, 0.1154, -0.2018, -0.1350, 1.0000), tol = 1e-4, label = "corr smsa")
  expect_manual_row_approx(cr, "^\\s*ind\\s+", c(-0.1778, -0.0475, 0.2260, -0.0769, -0.0689, 1.0000), tol = 1e-4, label = "corr ind")
  expect_manual_row_approx(cr, "^\\s*ed\\s+", c(-0.0012, -0.1196, -0.6194, -0.1216, 0.1843, -0.2365, 1.0000), tol = 1e-4, label = "corr ed")

  # Hausman-Taylor estimation checks
  ht <- manual_section(res, "HT_START", "HT_END")
  expect_manual_output_match(ht, "Hausman-Taylor estimation")
  expect_manual_output_match(ht, "Number of obs\\s*=\\s*4,165")
  expect_manual_output_match(ht, "Group variable:\\s*id")
  expect_manual_output_match(ht, "Number of groups\\s*=\\s*595")
  expect_manual_output_match(ht, "min\\s*=\\s*7")
  expect_manual_output_match(ht, "avg\\s*=\\s*7")
  expect_manual_output_match(ht, "max\\s*=\\s*7")
  expect_manual_output_match(ht, "Random effects u_i ~ i\\.i\\.d\\.")
  expect_manual_output_match(ht, "Wald chi2\\(12\\)\\s*=\\s*6891\\.87")
  expect_manual_output_match(ht, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(ht, "^\\s*TVexogenous\\s*$")
  expect_manual_output_match(ht, "^\\s*TVendogenous\\s*$")
  expect_manual_output_match(ht, "^\\s*TIexogenous\\s*$")
  expect_manual_output_match(ht, "^\\s*TIendogenous\\s*$")

  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(ht, "^\\s*occ\\s+", c(-0.0207047, 0.0137809, -1.50, 0.133, -0.0477149, 0.0063055), tol = ci_tol, label = "HT occ")
  expect_manual_row_approx(ht, "^\\s*south\\s+", c(0.0074398, 0.031955, 0.23, 0.816, -0.0551908, 0.0700705), tol = ci_tol, label = "HT south")
  expect_manual_row_approx(ht, "^\\s*smsa\\s+", c(-0.0418334, 0.0189581, -2.21, 0.027, -0.0789906, -0.0046761), tol = ci_tol, label = "HT smsa")
  expect_manual_row_approx(ht, "^\\s*ind\\s+", c(0.0136039, 0.0152374, 0.89, 0.372, -0.0162608, 0.0434686), tol = ci_tol, label = "HT ind")
  expect_manual_row_approx(ht, "^\\s*exp\\s+", c(0.1131328, 0.002471, 45.79, 0.000, 0.1082898, 0.1179758), tol = ci_tol, label = "HT exp")
  expect_manual_row_approx(ht, "^\\s*exp2\\s+", c(-0.0004189, 0.0000546, -7.67, 0.000, -0.0005259, -0.0003119), tol = ci_tol, label = "HT exp2")
  expect_manual_row_approx(ht, "^\\s*wks\\s+", c(0.0008374, 0.0005997, 1.40, 0.163, -0.0003381, 0.0020129), tol = ci_tol, label = "HT wks")
  expect_manual_row_approx(ht, "^\\s*ms\\s+", c(-0.0298508, 0.01898, -1.57, 0.116, -0.0670508, 0.0073493), tol = ci_tol, label = "HT ms")
  expect_manual_row_approx(ht, "^\\s*union\\s+", c(0.0327714, 0.0149084, 2.20, 0.028, 0.0035514, 0.0619914), tol = ci_tol, label = "HT union")
  expect_manual_row_approx(ht, "^\\s*fem\\s+", c(-0.1309236, 0.126659, -1.03, 0.301, -0.3791707, 0.1173234), tol = ci_tol, label = "HT fem")
  expect_manual_row_approx(ht, "^\\s*blk\\s+", c(-0.2857479, 0.1557019, -1.84, 0.066, -0.5909179, 0.0194221), tol = ci_tol, label = "HT blk")
  expect_manual_row_approx(ht, "^\\s*ed\\s+", c(0.137944, 0.0212485, 6.49, 0.000, 0.0962977, 0.1795902), tol = ci_tol, label = "HT ed")
  expect_manual_row_approx(ht, "^\\s*_cons\\s+", c(2.912726, 0.2836522, 10.27, 0.000, 2.356778, 3.468674), tol = ci_tol, label = "HT _cons")
  expect_manual_row_approx(ht, "^\\s*sigma_u\\s+", c(0.94180304), tol = 1e-4, label = "HT sigma_u")
  expect_manual_row_approx(ht, "^\\s*sigma_e\\s+", c(0.15180273), tol = 1e-4, label = "HT sigma_e")
  expect_manual_row_approx(ht, "^\\s*rho\\s+", c(0.97467788), tol = 1e-4, label = "HT rho")

  # Stored e() results for HT
  expect_manual_num_approx(res, "HT_N", 4165, tol = 0)
  expect_manual_num_approx(res, "HT_NG", 595, tol = 0)
  expect_manual_num_approx(res, "HT_DFM", 12, tol = 0)
  expect_manual_num_approx(res, "HT_GMIN", 7, tol = 0)
  expect_manual_num_approx(res, "HT_GAVG", 7, tol = 1e-4)
  expect_manual_num_approx(res, "HT_GMAX", 7, tol = 0)
  expect_manual_num_approx(res, "HT_TCON", 1, tol = 0)
  expect_manual_num_approx(res, "HT_TBAR", 7, tol = 1e-4)
  expect_manual_num_approx(res, "HT_SIGMAU", 0.94180304, tol = 1e-4)
  expect_manual_num_approx(res, "HT_SIGMAE", 0.15180273, tol = 1e-4)
  expect_manual_num_approx(res, "HT_RHO", 0.97467788, tol = 1e-4)
  expect_manual_num_approx(res, "HT_CHI2", 6891.87, tol = 1e-2)
  expect_manual_num_approx(res, "HT_RANK", 13, tol = 0)
  expect_identical(manual_tag(res, "HT_CMD"), "xthtaylor")
  expect_identical(manual_tag(res, "HT_DEP"), "lwage")
  expect_identical(manual_tag(res, "HT_IVAR"), "id")
  expect_identical(manual_tag(res, "HT_TITLE"), "Hausman-Taylor")
  expect_identical(manual_tag(res, "HT_CHI2TYPE"), "Wald")
  expect_identical(manual_tag(res, "HT_TVEXOG"), "occ south smsa ind")
  expect_identical(manual_tag(res, "HT_TVENDOG"), "exp exp2 wks ms union")
  expect_identical(manual_tag(res, "HT_TIEXOG"), "fem blk")
  expect_identical(manual_tag(res, "HT_TIENDOG"), "ed")

  # Amemiya-MaCurdy estimation checks
  am <- manual_section(res, "AM_START", "AM_END")
  expect_manual_output_match(am, "Amemiya-MaCurdy estimation")
  expect_manual_output_match(am, "Number of obs\\s*=\\s*4,165")
  expect_manual_output_match(am, "Group variable:\\s*id")
  expect_manual_output_match(am, "Time variable:\\s*t")
  expect_manual_output_match(am, "Number of groups\\s*=\\s*595")
  expect_manual_output_match(am, "Wald chi2\\(12\\)\\s*=\\s*6879\\.20")
  expect_manual_output_match(am, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(am, "^\\s*occ\\s+", c(-0.0208498, 0.0137653, -1.51, 0.130, -0.0478292, 0.0061297), tol = ci_tol, label = "AM occ")
  expect_manual_row_approx(am, "^\\s*south\\s+", c(0.0072818, 0.0319365, 0.23, 0.820, -0.0553126, 0.0698761), tol = ci_tol, label = "AM south")
  expect_manual_row_approx(am, "^\\s*smsa\\s+", c(-0.0419507, 0.0189471, -2.21, 0.027, -0.0790864, -0.0048149), tol = ci_tol, label = "AM smsa")
  expect_manual_row_approx(am, "^\\s*ind\\s+", c(0.0136289, 0.015229, 0.89, 0.371, -0.0162194, 0.0434771), tol = ci_tol, label = "AM ind")
  expect_manual_row_approx(am, "^\\s*exp\\s+", c(0.1129704, 0.0024688, 45.76, 0.000, 0.1081316, 0.1178093), tol = ci_tol, label = "AM exp")
  expect_manual_row_approx(am, "^\\s*exp2\\s+", c(-0.0004214, 0.0000546, -7.72, 0.000, -0.0005283, -0.0003145), tol = ci_tol, label = "AM exp2")
  expect_manual_row_approx(am, "^\\s*wks\\s+", c(0.0008381, 0.0005995, 1.40, 0.162, -0.0003368, 0.002013), tol = ci_tol, label = "AM wks")
  expect_manual_row_approx(am, "^\\s*ms\\s+", c(-0.0300894, 0.0189674, -1.59, 0.113, -0.0672649, 0.0070861), tol = ci_tol, label = "AM ms")
  expect_manual_row_approx(am, "^\\s*union\\s+", c(0.0324752, 0.0148939, 2.18, 0.029, 0.0032837, 0.0616667), tol = ci_tol, label = "AM union")
  expect_manual_row_approx(am, "^\\s*fem\\s+", c(-0.132008, 0.1266039, -1.04, 0.297, -0.380147, 0.1161311), tol = ci_tol, label = "AM fem")
  expect_manual_row_approx(am, "^\\s*blk\\s+", c(-0.2859004, 0.1554857, -1.84, 0.066, -0.5906468, 0.0188459), tol = ci_tol, label = "AM blk")
  expect_manual_row_approx(am, "^\\s*ed\\s+", c(0.1372049, 0.0205695, 6.67, 0.000, 0.0968894, 0.1775205), tol = ci_tol, label = "AM ed")
  expect_manual_row_approx(am, "^\\s*_cons\\s+", c(2.927338, 0.2751274, 10.64, 0.000, 2.388098, 3.466578), tol = ci_tol, label = "AM _cons")
  expect_manual_row_approx(am, "^\\s*sigma_u\\s+", c(0.94180304), tol = 1e-4, label = "AM sigma_u")
  expect_manual_row_approx(am, "^\\s*sigma_e\\s+", c(0.15180273), tol = 1e-4, label = "AM sigma_e")
  expect_manual_row_approx(am, "^\\s*rho\\s+", c(0.97467788), tol = 1e-4, label = "AM rho")

  # Stored e() results for AM
  expect_manual_num_approx(res, "AM_N", 4165, tol = 0)
  expect_manual_num_approx(res, "AM_NG", 595, tol = 0)
  expect_manual_num_approx(res, "AM_DFM", 12, tol = 0)
  expect_manual_num_approx(res, "AM_SIGMAU", 0.94180304, tol = 1e-4)
  expect_manual_num_approx(res, "AM_SIGMAE", 0.15180273, tol = 1e-4)
  expect_manual_num_approx(res, "AM_RHO", 0.97467788, tol = 1e-4)
  expect_manual_num_approx(res, "AM_CHI2", 6879.20, tol = 1e-2)
  expect_identical(manual_tag(res, "AM_TITLE"), "Amemiya-MaCurdy")
  expect_identical(manual_tag(res, "AM_TVAR"), "t")
  expect_identical(manual_tag(res, "AM_CMD"), "xthtaylor")
})

test_that("xthtaylor: technical note weak-instrument simulation", {
  res <- run_manual_example(
    c(
      'use "xthtaylor1.dta", clear',
      'display "CORR_START"',
      "correlate ui z1 z2 x1a x1b x2 eit",
      'display "CORR_END"',
      'display "HT_START"',
      "xthtaylor yit x1a x1b x2 z1 z2, endog(x2 z2)",
      'display "HT_END"',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_DFM=" e(df_m)',
      'display "E_CHI2=" e(chi2)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHO=" e(rho)'
    ),
    data = "xthtaylor1"
  )

  expect_identical(res$status, 0L, info = res$output)

  cr <- manual_section(res, "CORR_START", "CORR_END")
  expect_manual_output_match(cr, "\\(obs=10,000\\)")
  expect_manual_row_approx(cr, "^\\s*ui\\s+", c(1.0000), tol = 1e-4, label = "corr ui")
  expect_manual_row_approx(cr, "^\\s*z1\\s+", c(0.0268, 1.0000), tol = 1e-4, label = "corr z1")
  expect_manual_row_approx(cr, "^\\s*z2\\s+", c(0.8777, 0.0286, 1.0000), tol = 1e-4, label = "corr z2")
  expect_manual_row_approx(cr, "^\\s*x1a\\s+", c(-0.0145, 0.0065, -0.0034, 1.0000), tol = 1e-4, label = "corr x1a")
  expect_manual_row_approx(cr, "^\\s*x1b\\s+", c(0.0026, 0.0079, 0.0038, -0.0030, 1.0000), tol = 1e-4, label = "corr x1b")
  expect_manual_row_approx(cr, "^\\s*x2\\s+", c(0.8765, 0.0191, 0.7671, -0.0192, 0.0037, 1.0000), tol = 1e-4, label = "corr x2")
  expect_manual_row_approx(cr, "^\\s*eit\\s+", c(0.0060, -0.0198, 0.0123, -0.0100, -0.0138, 0.0092, 1.0000), tol = 1e-4, label = "corr eit")

  ht <- manual_section(res, "HT_START", "HT_END")
  expect_manual_output_match(ht, "Hausman-Taylor estimation")
  expect_manual_output_match(ht, "Number of obs\\s*=\\s*10,000")
  expect_manual_output_match(ht, "Group variable:\\s*id")
  expect_manual_output_match(ht, "Number of groups\\s*=\\s*1,000")
  expect_manual_output_match(ht, "Wald chi2\\(5\\)\\s*=\\s*24172\\.91")
  expect_manual_output_match(ht, "Prob > chi2\\s*=\\s*0\\.0000")

  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(ht, "^\\s*x1a\\s+", c(2.959736, 0.0330233, 89.63, 0.000, 2.895011, 3.02446), tol = ci_tol, rel_tol = 1e-4, label = "weak x1a")
  expect_manual_row_approx(ht, "^\\s*x1b\\s+", c(2.953891, 0.0333051, 88.69, 0.000, 2.888614, 3.019168), tol = ci_tol, rel_tol = 1e-4, label = "weak x1b")
  expect_manual_row_approx(ht, "^\\s*x2\\s+", c(3.022685, 0.033085, 91.36, 0.000, 2.957839, 3.08753), tol = ci_tol, rel_tol = 1e-4, label = "weak x2")
  expect_manual_row_approx(ht, "^\\s*z1\\s+", c(2.709179, 0.587031, 4.62, 0.000, 1.55862, 3.859739), tol = ci_tol, rel_tol = 1e-4, label = "weak z1")
  expect_manual_row_approx(ht, "^\\s*z2\\s+", c(9.525973, 8.572966, 1.11, 0.266, -7.276732, 26.32868), tol = ci_tol, rel_tol = 1e-4, label = "weak z2")
  expect_manual_row_approx(ht, "^\\s*_cons\\s+", c(2.837072, 0.4276595, 6.63, 0.000, 1.998875, 3.675269), tol = ci_tol, rel_tol = 1e-4, label = "weak _cons")
  expect_manual_row_approx(ht, "^\\s*sigma_u\\s+", c(8.729479), tol = 1e-4, rel_tol = 1e-4, label = "weak sigma_u")
  expect_manual_row_approx(ht, "^\\s*sigma_e\\s+", c(3.1657492), tol = 1e-4, rel_tol = 1e-4, label = "weak sigma_e")
  expect_manual_row_approx(ht, "^\\s*rho\\s+", c(0.88377062), tol = 1e-4, label = "weak rho")

  expect_manual_num_approx(res, "E_N", 10000, tol = 0)
  expect_manual_num_approx(res, "E_NG", 1000, tol = 0)
  expect_manual_num_approx(res, "E_DFM", 5, tol = 0)
  expect_manual_num_approx(res, "E_CHI2", 24172.91, tol = 1e-2)
  expect_manual_num_approx(res, "E_SIGMAU", 8.729479, tol = 1e-4)
  expect_manual_num_approx(res, "E_SIGMAE", 3.1657492, tol = 1e-4)
  expect_manual_num_approx(res, "E_RHO", 0.88377062, tol = 1e-4)
})

test_that("xthtaylor: manual example 2 constant() and varying() checks on subsample", {
  res <- run_manual_example(
    c(
      'use "xthtaylor2.dta", clear',
      'display "FULL_START"',
      "xthtaylor yit x1a x1b x1c x2 z1 z2, endog(x2 z2)",
      'display "FULL_END"',
      'display "FULL_CHI2=" e(chi2)',
      'display "FULL_TVEXOG=" e(TVexogenous)',
      'display "FULL_TIEXOG=" e(TIexogenous)',
      'display "SUB_START"',
      "xthtaylor yit x1a x1b x1c x2 z1 z2 if t<9, endog(x2 z2)",
      'display "SUB_END"',
      'display "SUB_N=" e(N)',
      'display "SUB_CHI2=" e(chi2)',
      'display "SUB_SIGMAU=" e(sigma_u)',
      'display "SUB_SIGMAE=" e(sigma_e)',
      'display "SUB_RHO=" e(rho)',
      'display "SUB_TVEXOG=" e(TVexogenous)',
      'display "SUB_TIEXOG=" e(TIexogenous)',
      'display "CONST_ERR_START"',
      "capture noisily xthtaylor yit x1a x1b x1c x2 z1 z2 if t<9, endog(x2 z2) constant(z1 z2)",
      'display "CONST_ERR_RC=" _rc',
      'display "CONST_ERR_END"',
      'display "VAR_ERR_START"',
      "capture noisily xthtaylor yit x1a x1b x1c x2 z1 z2 if t<9, endog(x2 z2) varying(x1a x1b x1c x2)",
      'display "VAR_ERR_RC=" _rc',
      'display "VAR_ERR_END"'
    ),
    data = "xthtaylor2"
  )

  expect_identical(res$status, 0L, info = res$output)

  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # Full sample: x1c is time-varying
  full <- manual_section(res, "FULL_START", "FULL_END")
  expect_manual_output_match(full, "Number of obs\\s*=\\s*10,000")
  expect_manual_output_match(full, "Number of groups\\s*=\\s*1,000")
  expect_manual_output_match(full, "Wald chi2\\(6\\)\\s*=\\s*10341\\.63")
  expect_manual_output_match(full, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_text_match(full, "TVexogenous[\\s\\S]*x1c[\\s\\S]*TVendogenous")
  expect_manual_row_approx(full, "^\\s*x1a\\s+", c(3.023647, 0.0570274, 53.02, 0.000, 2.911875, 3.135418), tol = ci_tol, rel_tol = 1e-4, label = "full x1a")
  expect_manual_row_approx(full, "^\\s*x1b\\s+", c(2.966666, 0.0572659, 51.81, 0.000, 2.854427, 3.078905), tol = ci_tol, rel_tol = 1e-4, label = "full x1b")
  expect_manual_row_approx(full, "^\\s*x1c\\s+", c(0.2355318, 0.123502, 1.91, 0.057, -0.0065276, 0.4775912), tol = ci_tol, label = "full x1c")
  expect_manual_row_approx(full, "^\\s*x2\\s+", c(14.17476, 3.128385, 4.53, 0.000, 8.043234, 20.30628), tol = ci_tol, rel_tol = 1e-4, label = "full x2")
  expect_manual_row_approx(full, "^\\s*z1\\s+", c(1.741709, 0.4280022, 4.07, 0.000, 0.9028398, 2.580578), tol = ci_tol, rel_tol = 1e-4, label = "full z1")
  expect_manual_row_approx(full, "^\\s*z2\\s+", c(7.983849, 0.6970903, 11.45, 0.000, 6.617577, 9.350121), tol = ci_tol, rel_tol = 1e-4, label = "full z2")
  expect_manual_row_approx(full, "^\\s*_cons\\s+", c(2.146038, 0.3794179, 5.66, 0.000, 1.402393, 2.889684), tol = ci_tol, rel_tol = 1e-4, label = "full _cons")
  expect_manual_row_approx(full, "^\\s*sigma_u\\s+", c(5.6787791), tol = 1e-4, rel_tol = 1e-4, label = "full sigma_u")
  expect_manual_row_approx(full, "^\\s*sigma_e\\s+", c(3.1806188), tol = 1e-4, rel_tol = 1e-4, label = "full sigma_e")
  expect_manual_row_approx(full, "^\\s*rho\\s+", c(0.76120931), tol = 1e-4, label = "full rho")
  expect_manual_num_approx(res, "FULL_CHI2", 10341.63, tol = 1e-2)
  expect_identical(manual_tag(res, "FULL_TVEXOG"), "x1a x1b x1c")
  expect_identical(manual_tag(res, "FULL_TIEXOG"), "z1")

  # Subsample t < 9: x1c becomes time-invariant
  sub <- manual_section(res, "SUB_START", "SUB_END")
  expect_manual_output_match(sub, "Number of obs\\s*=\\s*8,000")
  expect_manual_output_match(sub, "Number of groups\\s*=\\s*1,000")
  expect_manual_output_match(sub, "min\\s*=\\s*8")
  expect_manual_output_match(sub, "avg\\s*=\\s*8")
  expect_manual_output_match(sub, "max\\s*=\\s*8")
  expect_manual_output_match(sub, "Wald chi2\\(6\\)\\s*=\\s*15354\\.87")
  expect_manual_output_match(sub, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_text_match(sub, "TIexogenous[\\s\\S]*x1c[\\s\\S]*TIendogenous")
  expect_manual_row_approx(sub, "^\\s*x1a\\s+", c(3.051966, 0.0367026, 83.15, 0.000, 2.98003, 3.123901), tol = ci_tol, rel_tol = 1e-4, label = "sub x1a")
  expect_manual_row_approx(sub, "^\\s*x1b\\s+", c(2.967822, 0.0368144, 80.62, 0.000, 2.895667, 3.039977), tol = ci_tol, rel_tol = 1e-4, label = "sub x1b")
  expect_manual_row_approx(sub, "^\\s*x2\\s+", c(0.7361217, 3.199764, 0.23, 0.818, -5.5353, 7.007543), tol = ci_tol, rel_tol = 1e-4, label = "sub x2")
  expect_manual_row_approx(sub, "^\\s*x1c\\s+", c(3.215907, 0.5657191, 5.68, 0.000, 2.107118, 4.324696), tol = ci_tol, rel_tol = 1e-4, label = "sub x1c")
  expect_manual_row_approx(sub, "^\\s*z1\\s+", c(3.347644, 0.5819756, 5.75, 0.000, 2.206992, 4.488295), tol = ci_tol, rel_tol = 1e-4, label = "sub z1")
  expect_manual_row_approx(sub, "^\\s*z2\\s+", c(2.010578, 1.143982, 1.76, 0.079, -0.231586, 4.252742), tol = ci_tol, rel_tol = 1e-4, label = "sub z2")
  expect_manual_row_approx(sub, "^\\s*_cons\\s+", c(3.257004, 0.5295828, 6.15, 0.000, 2.219041, 4.294967), tol = ci_tol, rel_tol = 1e-4, label = "sub _cons")
  expect_manual_row_approx(sub, "^\\s*sigma_u\\s+", c(15.445594), tol = 1e-4, rel_tol = 1e-4, label = "sub sigma_u")
  expect_manual_row_approx(sub, "^\\s*sigma_e\\s+", c(3.175083), tol = 1e-4, rel_tol = 1e-4, label = "sub sigma_e")
  expect_manual_row_approx(sub, "^\\s*rho\\s+", c(0.95945606), tol = 1e-4, label = "sub rho")
  expect_manual_num_approx(res, "SUB_N", 8000, tol = 0)
  expect_manual_num_approx(res, "SUB_CHI2", 15354.87, tol = 1e-2)
  expect_manual_num_approx(res, "SUB_SIGMAU", 15.445594, tol = 1e-4)
  expect_manual_num_approx(res, "SUB_SIGMAE", 3.175083, tol = 1e-4)
  expect_manual_num_approx(res, "SUB_RHO", 0.95945606, tol = 1e-4)
  expect_identical(manual_tag(res, "SUB_TVEXOG"), "x1a x1b")
  expect_identical(manual_tag(res, "SUB_TIEXOG"), "x1c z1")

  # Error checks for constant() and varying() assertions
  ce <- manual_section(res, "CONST_ERR_START", "CONST_ERR_END")
  expect_manual_output_match(ce, "x1c not included in constant\\(\\)")
  expect_manual_num_approx(res, "CONST_ERR_RC", 198, tol = 0)

  ve <- manual_section(res, "VAR_ERR_START", "VAR_ERR_END")
  expect_manual_num_approx(res, "VAR_ERR_RC", 198, tol = 0)
})
