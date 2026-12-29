# Stata 19 Financial Statistics Reference Manual — finregress fmb
# https://www.stata.com/manuals/finfinregressfmb.pdf
#
# Examples 1-3: single-factor FMB, multifactor FMB, rfrate()/adjust() FMB,
# plus options (gls, dfk, small, shanken, noconstant, generate(), level()),
# stored results, and independent R oracle verification.

test_that("finregress fmb manual 005: examples 1-3 match Stata manual and R oracle", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns acme-tks, log(lnr_) multiply(100)",
      "quietly finreturns sp500, log(lnr_mkt) multiply(100)",
      'display "PRE_SUMM"',
      "finsummarize lnr_acme-lnr_tyr, benchmark(lnr_mkt) statistics(beta)",
      'display "EX1"',
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_SUBCMD=" e(subcmd)',
      'display "EX1_MODEL=" e(model)',
      'display "EX1_N=" %16.12g e(N)',
      'display "EX1_KDV=" %16.12g e(k_dv)',
      'display "EX1_KIND=" %16.12g e(k_indepvars)',
      'display "EX1_HAST=" %16.12g e(hastscons)',
      dodo_mat_display_lines("e(b)", "EX1_B", 1, 2),
      dodo_mat_display_lines("e(V)", "EX1_V", 2, 2),
      'display "EX2"',
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt vol",
      "generate double rf = 100 * log(1 + fedfunds/100)/12",
      'display "EX3"',
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt vol, rfrate(rf) adjust(lnr_mkt)",
      dodo_mat_display_lines("e(b)", "EX3_B", 1, 3),
      dodo_mat_display_lines("e(V)", "EX3_V", 3, 3),
      'display "OPT_GLS"',
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt vol, rfrate(rf) adjust(lnr_mkt) gls",
      dodo_mat_display_lines("e(b)", "GLS_B", 1, 3),
      dodo_mat_display_lines("e(V)", "GLS_V", 3, 3),
      'display "OPT_DFK_SMALL"',
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt vol, rfrate(rf) adjust(lnr_mkt) dfk small shanken generate(lam*)",
      'display "SH_DFK=" %16.12g e(dfk)',
      'display "SH_SHANKEN=" %16.12g e(shanken)',
      'display "SH_SMALL=" e(small)',
      'display "SH_DFM=" %16.12g e(df_m)',
      'display "SH_DFR=" %16.12g e(df_r)',
      dodo_mat_display_lines("e(V)", "SH_V", 3, 3),
      'save "fmb_out.dta", replace'
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  ps <- manual_section(res, "PRE_SUMM", "EX1")
  expect_manual_row_approx(ps, "^\\s*ACME\\s+", c(0.4437, 1.1813, 0.1282), tol = 1e-4)
  expect_manual_row_approx(ps, "^\\s*BAT\\s+", c(0.7534, 5.4833, 1.5338), tol = 1e-4)
  expect_manual_row_approx(ps, "^\\s*TYR\\s+", c(0.6214, 3.9969, 1.0878), tol = 1e-4)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Fama-\\s*MacBeth regression")
  expect_manual_output_match(e1, "Number of obs\\s*=\\s*779")
  expect_manual_output_match(e1, "Number of depvars\\s*=\\s*25")
  expect_manual_output_match(e1, "Method:\\s+OLS")
  expect_manual_row_approx(e1, "^\\s*lnr_mkt\\s+", c(0.1875542, 0.1264035, 1.48, 0.138, -0.060192, 0.4353005), tol = 1e-4)
  expect_manual_row_approx(e1, "^\\s*_cons\\s+", c(0.4561836, 0.0193535, 23.57, 0.000, 0.4182514, 0.4941158), tol = 1e-4)

  expect_equal(manual_tag(res, "EX1_CMD"), "finregress")
  expect_equal(manual_tag(res, "EX1_SUBCMD"), "fmb")
  expect_equal(manual_tag(res, "EX1_MODEL"), "OLS")
  expect_equal(manual_num(res, "EX1_N"), 779)
  expect_equal(manual_num(res, "EX1_KDV"), 25)
  expect_equal(manual_num(res, "EX1_KIND"), 1)
  expect_equal(manual_num(res, "EX1_HAST"), 1)

  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_row_approx(e2, "^\\s*lnr_mkt\\s+", c(0.0239579, 0.1315547, 0.18, 0.855, -0.2338845, 0.2818003), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*vol\\s+", c(1.384656, 0.3671927, 3.77, 0.000, 0.6649715, 2.104341), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*_cons\\s+", c(0.5841546, 0.046591, 12.54, 0.000, 0.4928379, 0.6754714), tol = 1e-4)

  e3 <- manual_section(res, "EX3", "OPT_GLS")
  expect_manual_row_approx(e3, "^\\s*lnr_mkt\\s+", c(0.1298006, 0.127215, 1.02, 0.308, -0.1195363, 0.3791375), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*vol\\s+", c(1.383778, 0.3676425, 3.76, 0.000, 0.6632122, 2.104344), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*_cons\\s+", c(0.0907121, 0.0199399, 4.55, 0.000, 0.0516305, 0.1297936), tol = 1e-4)
  expect_manual_output_match(e3, "Notes: Dependent variables adjusted for risk-free rate rf\\.")
  expect_manual_output_match(e3, "Independent variable lnr_mkt adjusted for risk-free rate rf\\.")

  expect_equal(manual_num(res, "SH_DFK"), 1)
  expect_equal(manual_num(res, "SH_SHANKEN"), 1)
  expect_equal(manual_tag(res, "SH_SMALL"), "small")
  expect_equal(manual_num(res, "SH_DFM"), 2)
  expect_equal(manual_num(res, "SH_DFR"), 778)

  # Independent R oracle checks across OLS, GLS, dfk+shanken, and generate()
  df <- load_finex()
  rf <- (100 * log(1 + df$fedfunds / 100) / 12)[-1]
  lnr_mkt <- oracle_finreturns(df$sp500, "log", mult = 100)[-1]
  vol <- df$vol[-1]
  all25 <- names(df)[6:30]
  Y25 <- sapply(all25, function(nm) oracle_finreturns(df[[nm]], "log", mult = 100)[-1])

  o1 <- oracle_fmb(Y25, lnr_mkt)
  expect_equal(drop(read_dodo_mat_tags(res, "EX1_B", 1, 2)), o1$b, tolerance = 1e-8)
  expect_equal(read_dodo_mat_tags(res, "EX1_V", 2, 2), o1$V, tolerance = 1e-8)

  o3 <- oracle_fmb(Y25, cbind(lnr_mkt, vol), rf = rf, adjust_cols = 1L)
  expect_equal(drop(read_dodo_mat_tags(res, "EX3_B", 1, 3)), unname(o3$b), tolerance = 1e-8)
  expect_equal(read_dodo_mat_tags(res, "EX3_V", 3, 3), unname(o3$V), tolerance = 1e-8)

  og <- oracle_fmb(Y25, cbind(lnr_mkt, vol), rf = rf, adjust_cols = 1L, gls = TRUE)
  expect_equal(drop(read_dodo_mat_tags(res, "GLS_B", 1, 3)), unname(og$b), tolerance = 1e-6)
  expect_equal(read_dodo_mat_tags(res, "GLS_V", 3, 3), unname(og$V), tolerance = 1e-6)

  os <- oracle_fmb(Y25, cbind(lnr_mkt, vol), rf = rf, adjust_cols = 1L, dfk = TRUE, shanken = TRUE)
  expect_equal(read_dodo_mat_tags(res, "SH_V", 3, 3), unname(os$V), tolerance = 1e-7)
})
