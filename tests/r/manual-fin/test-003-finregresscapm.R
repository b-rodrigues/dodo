# Stata 19 Financial Statistics Reference Manual — finregress capm
# https://www.stata.com/manuals/finfinregresscapm.pdf
#
# Examples 1-2: single-factor and multifactor CAPM, plus options (noconstant,
# vce(unadjusted), vce(hac nwest 4), level(90), coeflegend), replay, stored
# results, and independent R oracle checks.

test_that("finregress capm manual 003: examples 1-2 match Stata manual and R oracle", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns acme-tyr, log(lnr_) multiply(100)",
      "quietly finreturns sp500, log(lnr_mkt) multiply(100)",
      "generate double rf = 100 * log(1 + fedfunds/100)/12",
      'display "EX1"',
      "finregress capm lnr_acme-lnr_tyr = lnr_mkt, rfrate(rf) adjust",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_SUBCMD=" e(subcmd)',
      'display "EX1_N=" %16.12g e(N)',
      'display "EX1_KDV=" %16.12g e(k_dv)',
      'display "EX1_KIND=" %16.12g e(k_indepvars)',
      'display "EX1_RF=" e(rfrate)',
      'display "EX1_ADJ=" e(indepvars_adj)',
      'display "EX1_VCE=" e(vce)',
      dodo_mat_display_lines("e(b)", "EX1_B", 1, 10),
      dodo_mat_display_lines("e(V)", "EX1_V", 10, 10),
      dodo_mat_display_lines("e(alpha)", "EX1_A", 1, 5),
      'display "EX2"',
      "finregress capm lnr_acme-lnr_tyr = lnr_mkt vol, rfrate(rf) adjust(lnr_mkt)",
      'display "EX2_ADJ=" e(indepvars_adj)',
      'display "EX2_UNADJ=" e(indepvars_unadj)',
      'display "REPLAY"',
      "finregress, level(90)",
      'display "UNADJ"',
      "finregress capm lnr_acme lnr_bat = lnr_mkt, rfrate(rf) adjust vce(unadjusted)",
      'display "UNADJ_VCETYPE=" e(vcetype)',
      'display "UNADJ_REPLAY"',
      "finregress",
      dodo_mat_display_lines("e(V)", "UNADJ_V", 4, 4),
      'display "HAC"',
      "finregress capm lnr_acme lnr_bat = lnr_mkt, rfrate(rf) adjust vce(hac nwest 4)",
      dodo_mat_display_lines("e(V)", "HAC_V", 4, 4),
      'display "NOCONS"',
      "finregress capm lnr_acme lnr_bat = lnr_mkt, rfrate(rf) adjust noconstant",
      'display "COEFLEG"',
      "finregress capm lnr_acme = lnr_mkt, rfrate(rf) adjust coeflegend"
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Capital asset pricing model")
  expect_manual_output_match(e1, "Sample:\\s+1955m2 thru 2019m12\\s+Number of obs\\s*=\\s*779")
  expect_manual_row_approx(e1, "^\\s*lnr_mkt\\s+", c(0.1316993, 0.0102147, 12.89, 0.000, 0.111679, 0.1517197), tol = 1e-4, label = "acme mkt")
  expect_manual_row_approx(e1, "^\\s*_cons\\s+", c(0.0322367, 0.0378174, 0.85, 0.394, -0.041884, 0.1063575), tol = 1e-4, label = "acme cons")
  expect_manual_row_approx(e1, "^\\s*lnr_mkt\\s+", c(1.530731, 0.0114377, 133.83, 0.000, 1.508314, 1.553148), tol = 1e-4, label = "bat mkt")
  expect_manual_row_approx(e1, "^\\s*_cons\\s+", c(0.0760026, 0.0416309, 1.83, 0.068, -0.0055925, 0.1575977), tol = 1e-4, label = "bat cons")
  expect_manual_row_approx(e1, "^\\s*lnr_mkt\\s+", c(1.871524, 0.012273, 152.49, 0.000, 1.847469, 1.895579), tol = 1e-4, label = "iron mkt")
  expect_manual_row_approx(e1, "^\\s*lnr_mkt\\s+", c(1.878887, 0.0123726, 151.86, 0.000, 1.854637, 1.903137), tol = 1e-4, label = "dune mkt")
  expect_manual_row_approx(e1, "^\\s*lnr_mkt\\s+", c(1.087576, 0.0117232, 92.77, 0.000, 1.064599, 1.110553), tol = 1e-4, label = "tyr mkt")
  expect_manual_output_match(e1, "Notes: Dependent variables adjusted for risk-free rate rf\\.")
  expect_manual_output_match(e1, "Independent variable lnr_mkt adjusted for risk-free rate rf\\.")

  expect_equal(manual_tag(res, "EX1_CMD"), "finregress")
  expect_equal(manual_tag(res, "EX1_SUBCMD"), "capm")
  expect_equal(manual_num(res, "EX1_N"), 779)
  expect_equal(manual_num(res, "EX1_KDV"), 5)
  expect_equal(manual_num(res, "EX1_KIND"), 1)
  expect_equal(manual_tag(res, "EX1_RF"), "rf")
  expect_equal(manual_tag(res, "EX1_ADJ"), "lnr_mkt")
  expect_equal(manual_tag(res, "EX1_VCE"), "robust")

  e2 <- manual_section(res, "EX2", "REPLAY")
  expect_manual_row_approx(e2, "^\\s*lnr_mkt\\s+", c(0.1483932, 0.0119328, 12.44, 0.000, 0.1250054, 0.171781), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*vol\\s+", c(-0.0966061, 0.0356362, -2.71, 0.007, -0.1664517, -0.0267604), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*vol\\s+", c(0.1175864, 0.0443886, 2.65, 0.008, 0.0305864, 0.2045865), tol = 1e-4)
  expect_equal(manual_tag(res, "EX2_ADJ"), "lnr_mkt")
  expect_equal(manual_tag(res, "EX2_UNADJ"), "vol")

  rep_sec <- manual_section(res, "REPLAY", "UNADJ")
  expect_manual_output_match(rep_sec, "\\[90% conf\\. interval\\]")
  expect_equal(manual_tag(res, "UNADJ_VCETYPE"), ".")
  unadj_sec <- manual_section(res, "UNADJ", "UNADJ_REPLAY")
  unadj_rep <- manual_section(res, "UNADJ_REPLAY", "HAC")
  expect_false(grepl("Unadjusted", unadj_sec$output, fixed = TRUE))
  expect_false(grepl("Unadjusted", unadj_rep$output, fixed = TRUE))
  expect_manual_output_match(manual_section(res, "COEFLEG"), "_b\\[lnr_acme:lnr_mkt\\]")

  # Independent R oracle checks on e(b), e(V), e(alpha)
  df <- load_finex()
  rf <- (100 * log(1 + df$fedfunds / 100) / 12)[-1]
  lnr_mkt <- oracle_finreturns(df$sp500, "log", mult = 100)[-1]
  Y5 <- sapply(c("acme", "bat", "iron", "dune", "tyr"), function(nm) oracle_finreturns(df[[nm]], "log", mult = 100)[-1])
  o1 <- oracle_capm(Y5, lnr_mkt, rf = rf, adjust_cols = 1L, vce = "robust")
  b_got <- drop(read_dodo_mat_tags(res, "EX1_B", 1, 10))
  V_got <- read_dodo_mat_tags(res, "EX1_V", 10, 10)
  a_got <- drop(read_dodo_mat_tags(res, "EX1_A", 1, 5))
  expect_equal(b_got, as.numeric(o1$B), tolerance = 1e-8)
  expect_equal(V_got, o1$V, tolerance = 1e-7)
  expect_equal(a_got, as.numeric(o1$alpha), tolerance = 1e-8)

  o_u <- oracle_capm(Y5[, 1:2], lnr_mkt, rf = rf, adjust_cols = 1L, vce = "unadjusted")
  expect_equal(read_dodo_mat_tags(res, "UNADJ_V", 4, 4), o_u$V, tolerance = 1e-7)
  o_h <- oracle_capm(Y5[, 1:2], lnr_mkt, rf = rf, adjust_cols = 1L, vce = "hac", hac_lag = 4L)
  expect_equal(read_dodo_mat_tags(res, "HAC_V", 4, 4), o_h$V, tolerance = 1e-7)

  # Independent CRAN sandwich oracles on each equation's 2x2 diagonal VCE block
  xm <- lnr_mkt - rf
  for (k in seq_len(5L)) {
    mk <- stats::lm(I(Y5[, k] - rf) ~ xm)
    idx <- ((k - 1L) * 2L + 1L):(k * 2L)
    vhc <- unname(sandwich::vcovHC(mk, type = "HC0")[c(2, 1), c(2, 1)])
    expect_equal(V_got[idx, idx], vhc, tolerance = 1e-7)
  }
  hac_got <- read_dodo_mat_tags(res, "HAC_V", 4, 4)
  for (k in seq_len(2L)) {
    mk <- stats::lm(I(Y5[, k] - rf) ~ xm)
    idx <- ((k - 1L) * 2L + 1L):(k * 2L)
    vnw <- unname(sandwich::NeweyWest(mk, lag = 4, prewhite = FALSE, adjust = FALSE)[c(2, 1), c(2, 1)])
    expect_equal(hac_got[idx, idx], vnw, tolerance = 1e-7)
  }
})
