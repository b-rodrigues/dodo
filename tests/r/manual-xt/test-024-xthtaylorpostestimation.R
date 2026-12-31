# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xthtaylor postestimation
# https://www.stata.com/manuals/xtxthtaylorpostestimation.pdf
#
# Example 1 (psidextract.dta; without exp2 and wks):
#   use https://www.stata-press.com/data/r19/psidextract
#   xthtaylor lwage occ south smsa ind exp ms union fem blk ed, endog(exp ms union ed)
#   estimates store eq_ht
#   xtreg lwage occ south smsa ind exp ms union fem blk ed, fe
#   estimates store eq_fe
#   hausman eq_fe eq_ht, df(3)
#
# Example 2 (psidextract.dta; HT vs Amemiya-MaCurdy):
#   use https://www.stata-press.com/data/r19/psidextract
#   xthtaylor lwage occ south smsa ind exp ms union fem blk ed, endog(exp ms union ed)
#   estimates store eq_ht
#   xthtaylor lwage occ south smsa ind exp ms union fem blk ed, endog(exp ms union ed) amacurdy
#   estimates store eq_am
#   hausman eq_ht eq_am
#
# Additional coverage of documented postestimation commands:
#   predict (xb, stdp, ue, xbu, u, e), margins, estat summarize, estat vce,
#   test, lincom.

test_that("xthtaylor postestimation: manual examples 1 and 2 Hausman specification tests", {
  res <- run_manual_example(
    c(
      'use "psidextract.dta", clear',
      "quietly xthtaylor lwage occ south smsa ind exp ms union fem blk ed, endog(exp ms union ed)",
      "estimates store eq_ht",
      "quietly xtreg lwage occ south smsa ind exp ms union fem blk ed, fe",
      "estimates store eq_fe",
      'display "H1_START"',
      "hausman eq_fe eq_ht, df(3)",
      'display "H1_END"',
      'display "H1_CHI2=" r(chi2)',
      'display "H1_DF=" r(df)',
      'display "H1_P=" r(p)',
      "quietly xthtaylor lwage occ south smsa ind exp ms union fem blk ed, endog(exp ms union ed) amacurdy",
      "estimates store eq_am",
      'display "H2_START"',
      "hausman eq_ht eq_am",
      'display "H2_END"',
      'display "H2_CHI2=" r(chi2)',
      'display "H2_DF=" r(df)',
      'display "H2_P=" r(p)'
    ),
    data = "psidextract"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: hausman eq_fe eq_ht, df(3)
  h1 <- manual_section(res, "H1_START", "H1_END")
  expect_manual_row_approx(h1, "^\\s*occ\\s+", c(-0.0239323, -0.0231694, -0.0007629, 0.0002395), tol = 1e-4, label = "H1 occ")
  expect_manual_row_approx(h1, "^\\s*south\\s+", c(-0.0037282, 0.0062699, -0.0099982, 0.0124188), tol = 1e-4, label = "H1 south")
  expect_manual_row_approx(h1, "^\\s*smsa\\s+", c(-0.0436251, -0.0433518, -0.0002733, 0.0042296), tol = 1e-4, label = "H1 smsa")
  expect_manual_row_approx(h1, "^\\s*ind\\s+", c(0.021184, 0.0156376, 0.0055465, 0.0025159), tol = 1e-4, label = "H1 ind")
  expect_manual_row_approx(h1, "^\\s*exp\\s+", c(0.0965738, 0.0964748, 0.0000991, 0.000063), tol = 1e-4, label = "H1 exp")
  expect_manual_row_approx(h1, "^\\s*ms\\s+", c(-0.0299908, -0.0300703, 0.0000795, 0.000321), tol = 1e-4, label = "H1 ms")
  expect_manual_row_approx(h1, "^\\s*union\\s+", c(0.0349156, 0.0348494, 0.0000662, 0.0006336), tol = 1e-4, label = "H1 union")
  expect_manual_output_match(h1, "chi2\\(3\\)\\s*=\\s*\\(b-B\\)")
  expect_manual_output_match(h1, "=\\s*5\\.22\\s*$")
  expect_manual_output_match(h1, "Prob > chi2\\s*=\\s*0\\.1567")
  expect_manual_output_match(h1, "V_b-V_B is not positive definite")

  expect_manual_num_approx(res, "H1_CHI2", 5.22, tol = 1e-2)
  expect_manual_num_approx(res, "H1_DF", 3, tol = 0)
  expect_manual_num_approx(res, "H1_P", 0.1567, tol = 5e-4)

  # Example 2: hausman eq_ht eq_am
  h2 <- manual_section(res, "H2_START", "H2_END")
  expect_manual_row_approx(h2, "^\\s*occ\\s+", c(-0.0231694, -0.023354, 0.0001846, 0.0006485), tol = 1e-4, label = "H2 occ")
  expect_manual_row_approx(h2, "^\\s*south\\s+", c(0.0062699, 0.0060857, 0.0001842, 0.0010641), tol = 1e-4, label = "H2 south")
  expect_manual_row_approx(h2, "^\\s*smsa\\s+", c(-0.0433518, -0.0434638, 0.0001121, 0.0006297), tol = 1e-4, label = "H2 smsa")
  expect_manual_row_approx(h2, "^\\s*ind\\s+", c(0.0156376, 0.0156602, -0.0000226, 0.000492), tol = 1e-4, label = "H2 ind")
  expect_manual_row_approx(h2, "^\\s*exp\\s+", c(0.0964748, 0.0962147, 0.00026, 0.0000694), tol = 1e-4, label = "H2 exp")
  expect_manual_row_approx(h2, "^\\s*ms\\s+", c(-0.0300703, -0.0303139, 0.0002436, 0.0006735), tol = 1e-4, label = "H2 ms")
  expect_manual_row_approx(h2, "^\\s*union\\s+", c(0.0348494, 0.0345742, 0.0002752, 0.0006471), tol = 1e-4, label = "H2 union")
  expect_manual_row_approx(h2, "^\\s*fem\\s+", c(-0.1277756, -0.1287857, 0.0010101, 0.0036717), tol = 1e-4, label = "H2 fem")
  expect_manual_row_approx(h2, "^\\s*blk\\s+", c(-0.2911574, -0.291645, 0.0004876, 0.0082831), tol = 1e-4, label = "H2 blk")
  expect_manual_row_approx(h2, "^\\s*ed\\s+", c(0.1390257, 0.1380699, 0.0009558, 0.005436), tol = 1e-4, label = "H2 ed")
  expect_manual_output_match(h2, "chi2\\(10\\)\\s*=\\s*\\(b-B\\)")
  expect_manual_output_match(h2, "=\\s*14\\.42\\s*$")
  expect_manual_output_match(h2, "Prob > chi2\\s*=\\s*0\\.1548")

  expect_manual_num_approx(res, "H2_CHI2", 14.42, tol = 1e-2)
  expect_manual_num_approx(res, "H2_DF", 10, tol = 0)
  expect_manual_num_approx(res, "H2_P", 0.1548, tol = 5e-4)
})

test_that("xthtaylor postestimation: predict, margins, estat, test, and lincom", {
  res <- run_manual_example(
    c(
      'use "psidextract.dta", clear',
      "quietly xthtaylor lwage occ south smsa ind exp ms union fem blk ed, endog(exp ms union ed)",
      "predict p_xb, xb",
      "predict p_stdp, stdp",
      "predict p_ue, ue",
      "predict p_xbu, xbu",
      "predict p_u, u",
      "predict p_e, e",
      "gen double diff_xbu = abs(p_xbu - (p_xb + p_u))",
      "gen double diff_ue = abs(p_ue - (p_u + p_e))",
      "gen double diff_y = abs(lwage - (p_xb + p_ue))",
      "quietly summarize diff_xbu",
      'display "MAX_DIFF_XBU=" r(max)',
      "quietly summarize diff_ue",
      'display "MAX_DIFF_UE=" r(max)',
      "quietly summarize diff_y",
      'display "MAX_DIFF_Y=" r(max)',
      "quietly summarize p_xb",
      'display "MEAN_XB=" r(mean)',
      'display "N_XB=" r(N)',
      "quietly summarize p_u",
      'display "N_U=" r(N)',
      "quietly summarize p_stdp",
      'display "MIN_STDP=" r(min)',
      'display "MARGINS_START"',
      "margins, predict(xb)",
      'display "MARGINS_END"',
      'display "MARG_B=" r(b)[1,1]',
      'display "MARG_ERR_START"',
      "capture noisily margins, predict(u)",
      'display "MARG_ERR_RC=" _rc',
      'display "MARG_ERR_END"',
      'display "ESUM_START"',
      "estat summarize",
      'display "ESUM_END"',
      'display "EVCE_START"',
      "estat vce",
      'display "EVCE_END"',
      'display "TEST_START"',
      "test occ south smsa ind",
      'display "TEST_END"',
      'display "TEST_DF=" r(df)',
      'display "TEST_CHI2=" r(chi2)',
      'display "LINCOM_START"',
      "lincom exp + union",
      'display "LINCOM_END"',
      'display "LC_EST=" r(estimate)',
      'display "LC_EXPECTED=" (_b[exp] + _b[union])'
    ),
    data = "psidextract"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "N_XB", 4165, tol = 0)
  expect_manual_num_approx(res, "N_U", 4165, tol = 0)
  expect_manual_num_approx(res, "MAX_DIFF_XBU", 0, tol = 1e-8)
  expect_manual_num_approx(res, "MAX_DIFF_UE", 0, tol = 1e-8)
  expect_manual_num_approx(res, "MAX_DIFF_Y", 0, tol = 1e-8)
  expect_gt(manual_num(res, "MIN_STDP"), 0)

  # margins predict(xb) equals mean of fitted values; predict(u) is disallowed
  expect_equal(manual_num(res, "MARG_B"), manual_num(res, "MEAN_XB"), tolerance = 1e-6)
  expect_true(manual_num(res, "MARG_ERR_RC") != 0)

  es <- manual_section(res, "ESUM_START", "ESUM_END")
  expect_manual_output_match(es, "lwage")
  ev <- manual_section(res, "EVCE_START", "EVCE_END")
  expect_manual_output_match(ev, "exp")

  expect_manual_num_approx(res, "TEST_DF", 4, tol = 0)
  expect_gt(manual_num(res, "TEST_CHI2"), 0)
  expect_equal(manual_num(res, "LC_EST"), manual_num(res, "LC_EXPECTED"), tolerance = 1e-8)
})
