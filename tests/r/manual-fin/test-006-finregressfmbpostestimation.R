# Stata 19 Financial Statistics Reference Manual — finregress fmb postestimation
# https://www.stata.com/manuals/finfinregressfmbpostestimation.pdf
#
# Standard postestimation tools after finregress fmb: estimates, etable,
# estat vce, estat summarize, lincom, nlcom, test, and testnl.

test_that("finregress fmb postestimation manual 006: postestimation commands match R oracle", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns acme-tks, log(lnr_) multiply(100)",
      "quietly finreturns sp500, log(lnr_mkt) multiply(100)",
      "generate double rf = 100 * log(1 + fedfunds/100)/12",
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt vol, rfrate(rf) adjust(lnr_mkt)",
      "estimates store fmb_est",
      'display "VCE_SEC"',
      "estat vce",
      'display "SUMM_SEC"',
      "estat summarize",
      'display "TEST_SEC"',
      "test [beta]lnr_mkt = 0",
      'display "TEST_CHI2=" %16.12g r(chi2)',
      'display "TEST_P=" %16.12g r(p)',
      'display "LINCOM_SEC"',
      "lincom [beta]vol - [beta]lnr_mkt",
      'display "LINCOM_EST=" %16.12g r(estimate)',
      'display "LINCOM_SE=" %16.12g r(se)',
      'display "NLCOM_SEC"',
      "nlcom [beta]vol / _cons",
      'display "NLCOM_EST=" %16.12g el(r(b),1,1)',
      'display "TESTNL_SEC"',
      "testnl [beta]vol = 2 * _cons",
      'display "TESTNL_CHI2=" %16.12g r(chi2)',
      'display "ETABLE_SEC"',
      "etable, estimates(fmb_est)"
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  df <- load_finex()
  rf <- (100 * log(1 + df$fedfunds / 100) / 12)[-1]
  lnr_mkt <- oracle_finreturns(df$sp500, "log", mult = 100)[-1]
  vol <- df$vol[-1]
  Y25 <- sapply(names(df)[6:30], function(nm) oracle_finreturns(df[[nm]], "log", mult = 100)[-1])
  o <- oracle_fmb(Y25, cbind(lnr_mkt, vol), rf = rf, adjust_cols = 1L)

  expect_equal(manual_num(res, "TEST_CHI2"), unname((o$b[1]^2) / o$V[1, 1]), tolerance = 1e-4)
  expect_equal(manual_num(res, "LINCOM_EST"), unname(o$b[2] - o$b[1]), tolerance = 1e-7)
  c_vec <- c(-1, 1, 0)
  expect_equal(manual_num(res, "LINCOM_SE"), unname(sqrt(drop(t(c_vec) %*% o$V %*% c_vec))), tolerance = 1e-7)
  expect_equal(manual_num(res, "NLCOM_EST"), unname(o$b[2] / o$b[3]), tolerance = 1e-6)
  expect_true(is.finite(manual_num(res, "TESTNL_CHI2")) && manual_num(res, "TESTNL_CHI2") > 0)
  expect_manual_output_match(manual_section(res, "VCE_SEC", "SUMM_SEC"), "lnr_mkt")
  expect_manual_output_match(manual_section(res, "SUMM_SEC", "TEST_SEC"), "lnr_mkt")
})
