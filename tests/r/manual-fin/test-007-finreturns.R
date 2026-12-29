# Stata 19 Financial Statistics Reference Manual — finreturns
# https://www.stata.com/manuals/finfinreturns.pdf
#
# Examples 1-4: default simple returns, multiple vars & stub expansion,
# ratio/simple/log with stlabel, multiply()/add() with preview(), annualfreq(),
# plus fdiff, logannual, numbered, replace, nopreview, float, ceiling, if/in,
# error checks, r() stored results, and haven::read_dta() R oracle comparisons.

test_that("finreturns manual 007: examples 1-4 match Stata manual and R oracle", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "describe datestr-wgt",
      'display "EX1A"',
      "finreturns acme",
      'display "EX1B"',
      "finreturns bat iron",
      'display "EX1C_DESC"',
      "describe _simple*",
      'display "EX1D"',
      "finreturns acme-wgt, simple(r_)",
      "describe r*",
      'display "EX2"',
      "finreturns epg, ratio(ratio_epg) simple(net_epg) log(log_epg) stlabel",
      'display "EX2_DESC"',
      "describe *_epg",
      'display "EX3A"',
      "finreturns das, simple(r_das) multiply(100)",
      'display "EX3A_MULT=" r(multiply)',
      'display "EX3B"',
      "generate double ffr = -fedfunds/1200",
      "finreturns khc, simple(khc1) add(ffr) preview(in 1/5)",
      'display "EX3B_ADD=" r(add)',
      'display "EX4"',
      "finreturns afh, annual(afh_yr240) annualfreq(240)",
      'display "EX4_AF=" %16.12g r(annualfreq)',
      'display "EX4_CEIL=" %16.12g r(ceiling)',
      'display "EX4_VARS=" r(annualvars)',
      "finreturns sp500, fdiff(fd_sp) logannual(la_sp) float nopreview",
      "finreturns bat iron, simple(sn_) numbered replace nopreview",
      'display "NUM_VARS=" r(simplevars)',
      "capture finreturns acme, simple(dup_a) multiply(100) add(1)",
      'display "ERR_BOTH_RC=" _rc',
      "capture finreturns acme, simple(r_acme)",
      'display "ERR_DUP_RC=" _rc',
      'save "returns_out.dta", replace'
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1a <- manual_section(res, "EX1A", "EX1B")
  expect_manual_output_match(e1a, "Simple returns generated for variable acme:")
  expect_manual_row_approx(e1a, "^\\s*2\\.\\s+1955m2\\s+", c(10.24331, 0.02370763), tol = 1e-5)
  expect_manual_row_approx(e1a, "^\\s*7\\.\\s+1955m7\\s+", c(10.67278, -0.00809163), tol = 1e-5)
  expect_manual_row_approx(e1a, "^\\s*10\\.\\s+1955m10\\s+", c(10.48927, -0.00953793), tol = 1e-5)

  e1b <- manual_section(res, "EX1B", "EX1C_DESC")
  expect_manual_output_match(e1b, "Simple returns generated for variable bat:")
  expect_manual_row_approx(e1b, "^\\s*2\\.\\s+1955m2\\s+", c(10.63947, 0.06313206), tol = 1e-5)
  expect_manual_output_match(e1b, "Simple returns generated for variable iron:")
  expect_manual_row_approx(e1b, "^\\s*7\\.\\s+1955m7\\s+", c(13.68152, 0.15475758), tol = 1e-5)

  e1c <- manual_section(res, "EX1C_DESC", "EX1D")
  expect_manual_output_match(e1c, "_simple_acme\\s+double\\s+.*ACME")
  expect_manual_output_match(e1c, "_simple_bat\\s+double\\s+.*BAT")
  expect_manual_output_match(e1c, "_simple_iron\\s+double\\s+.*IRON")

  e2 <- manual_section(res, "EX2", "EX2_DESC")
  expect_manual_output_match(e2, "Ratio, simple, and log returns generated for variable epg:")
  expect_manual_row_approx(e2, "^\\s*2\\.\\s+1955m2\\s+", c(10.24591, 1.023814, 0.02381396, 0.02353483), tol = 1e-5)
  expect_manual_row_approx(e2, "^\\s*10\\.\\s+1955m10\\s+", c(12.04943, 0.94458278, -0.05541722, -0.05701195), tol = 1e-5)

  e2d <- manual_section(res, "EX2_DESC", "EX3A")
  expect_manual_output_match(e2d, "ratio_epg\\s+double\\s+.*Ratio returns for epg")
  expect_manual_output_match(e2d, "net_epg\\s+double\\s+.*Simple returns for epg")
  expect_manual_output_match(e2d, "log_epg\\s+double\\s+.*Log returns for epg")

  e3a <- manual_section(res, "EX3A", "EX3B")
  expect_manual_output_match(e3a, "\\(all returns multiplied by 100\\)")
  expect_manual_row_approx(e3a, "^\\s*2\\.\\s+1955m2\\s+", c(10.31771, 3.0816631), tol = 1e-4)
  expect_manual_row_approx(e3a, "^\\s*10\\.\\s+1955m10\\s+", c(10.59127, -4.278394), tol = 1e-4)
  expect_equal(manual_tag(res, "EX3A_MULT"), "100")

  e3b <- manual_section(res, "EX3B", "EX4")
  expect_manual_output_match(e3b, "\\(all returns adjusted additively by ffr\\)")
  expect_manual_row_approx(e3b, "^\\s*2\\.\\s+1955m2\\s+", c(10.34669, 0.03305012), tol = 1e-5)
  expect_manual_row_approx(e3b, "^\\s*5\\.\\s+1955m5\\s+", c(10.66776, 0.02054699), tol = 1e-5)
  expect_equal(manual_tag(res, "EX3B_ADD"), "ffr")

  e4 <- manual_section(res, "EX4")
  expect_manual_output_match(e4, "\\(annualization frequency m = 240\\)")
  expect_manual_row_approx(e4, "^\\s*2\\.\\s+1955m2\\s+", c(10.03054, 0.68326427), tol = 1e-4)
  expect_manual_row_approx(e4, "^\\s*3\\.\\s+1955m3\\s+", c(10.24619, 163.85376), tol = 1e-2)
  expect_manual_row_approx(e4, "^\\s*7\\.\\s+1955m7\\s+", c(11.34264, 6287254.9), tol = 100)
  expect_equal(manual_num(res, "EX4_AF"), 240)
  expect_equal(manual_num(res, "EX4_CEIL"), 0)
  expect_equal(manual_tag(res, "EX4_VARS"), "afh_yr240")
  expect_equal(manual_tag(res, "NUM_VARS"), "sn_1 sn_2")
  expect_true(manual_num(res, "ERR_BOTH_RC") != 0)
  expect_true(manual_num(res, "ERR_DUP_RC") != 0)

  # R oracle comparison via haven::read_dta()
  df <- load_finex()
  out <- haven::read_dta(file.path(res$workdir, "returns_out.dta"))
  expect_equal(as.numeric(out$`_simple_acme`), oracle_finreturns(df$acme, "simple"), tolerance = 1e-12)
  expect_equal(as.numeric(out$ratio_epg), oracle_finreturns(df$epg, "ratio"), tolerance = 1e-12)
  expect_equal(as.numeric(out$net_epg), oracle_finreturns(df$epg, "simple"), tolerance = 1e-12)
  expect_equal(as.numeric(out$log_epg), oracle_finreturns(df$epg, "log"), tolerance = 1e-12)
  expect_equal(as.numeric(out$r_das), oracle_finreturns(df$das, "simple", mult = 100), tolerance = 1e-10)
  expect_equal(as.numeric(out$khc1), oracle_finreturns(df$khc, "simple", add = -df$fedfunds / 1200), tolerance = 1e-12)
  expect_equal(as.numeric(out$afh_yr240), oracle_finreturns(df$afh, "annual", m = 240), tolerance = 1e-6)
  expect_equal(as.numeric(out$fd_sp), oracle_finreturns(df$sp500, "fdiff"), tolerance = 1e-5)
  expect_equal(as.numeric(out$la_sp), oracle_finreturns(df$sp500, "logannual", m = 12), tolerance = 1e-5)
  expect_equal(attr(out$ratio_epg, "label"), "Ratio returns for epg")
  expect_equal(attr(out$net_epg, "label"), "Simple returns for epg")
  expect_equal(attr(out$log_epg, "label"), "Log returns for epg")
})
