# Stata 19 Survey Data Reference Manual — Calibration
# https://www.stata.com/manuals/svycalibration.pdf
#
# Example 1: Population mean using linear regression calibration on smho,
# comparison with uncalibrated design, plus raking calibration and R oracles.

test_that("calibration manual 004: example 1 smho linear regression calibration and comparison", {
  res <- run_manual_example(
    c(
      'use "smho.dta", clear',
      'display "CAL_SET"',
      "svyset [pw=wt], strata(hosptype) regress(eoycnt i.hosptype#c.beds, noconstant totals(eoycnt=505345 1.hosptype#c.beds=37978 2.hosptype#c.beds=13066 3.hosptype#c.beds=9573 5.hosptype#c.beds=10077))",
      'display "CAL_MEAN"',
      "svy: mean exptotal",
      'display "CAL_POP=" %16.6f e(N_pop)',
      'display "CAL_DF=" e(df_r)',
      'display "ORIG_SET"',
      "svyset [pw=wt], strata(hosptype)",
      'display "ORIG_MEAN"',
      "svy: mean exptotal",
      'display "ORIG_POP=" %16.6f e(N_pop)'
    ),
    data = "smho"
  )
  expect_identical(res$status, 0L, info = res$output)

  cs <- manual_section(res, "CAL_SET", "CAL_MEAN")
  expect_manual_output_match(cs, "Calibration:\\s+regress")
  expect_manual_output_match(cs, "Strata 1:\\s+hosptype")

  cm <- manual_section(res, "CAL_MEAN", "ORIG_SET")
  expect_manual_output_match(cm, "Calibration:\\s+regress")
  expect_manual_num_approx(cm, "CAL_POP", 889.062959, tol = 1e-4)
  expect_manual_num_approx(cm, "CAL_DF", 116, tol = 0)
  expect_manual_row_approx(cm, "^\\s*exptotal\\s+", c(10.40552, 0.8560101, 8.710082, 12.10095), tol = 1e-3)

  om <- manual_section(res, "ORIG_MEAN")
  expect_manual_num_approx(om, "ORIG_POP", 725, tol = 1e-3)
  expect_manual_row_approx(om, "^\\s*exptotal\\s+", c(9.939402, 0.9487877, 8.060209, 11.8186), tol = 1e-3)
})

test_that("calibration manual 004: rake calibration, matrix totals, and R oracles", {
  ds <- load_svy_dta("smho")
  ds$b1 <- as.numeric(ds$hosptype == 1) * ds$beds
  ds$b2 <- as.numeric(ds$hosptype == 2) * ds$beds
  ds$b3 <- as.numeric(ds$hosptype == 3) * ds$beds
  ds$b5 <- as.numeric(ds$hosptype == 5) * ds$beds
  des <- survey::svydesign(id = ~1, strata = ~hosptype, weights = ~wt, data = ds)
  cal_pop <- c(eoycnt = 505345, b1 = 37978, b2 = 13066, b3 = 9573, b5 = 10077)

  stata_cal_mean_se <- function(calfun) {
    dc <- survey::calibrate(des, formula = ~0 + eoycnt + b1 + b2 + b3 + b5,
                            population = cal_pop, calfun = calfun)
    wc <- weights(dc)
    A <- cbind(ds$eoycnt, ds$b1, ds$b2, ds$b3, ds$b5)
    y <- ds$exptotal
    Mhat <- sum(wc)
    Yhat <- sum(wc * y)
    mu <- Yhat / Mhat
    ry <- stats::lm.wfit(A, y, wc)$residuals
    r1 <- stats::lm.wfit(A, rep(1, nrow(ds)), wc)$residuals
    z <- (Mhat * ry - Yhat * r1) / Mhat^2
    v <- sum(sapply(split(seq_len(nrow(ds)), ds$hosptype), function(idx) {
      nh <- length(idx)
      t <- wc[idx] * z[idx]
      (nh / (nh - 1)) * sum((t - mean(t))^2)
    }))
    list(mean = mu, se = sqrt(v), pop = Mhat)
  }
  r_lin <- stata_cal_mean_se("linear")
  r_rake <- stata_cal_mean_se("raking")

  res <- run_manual_example(
    c(
      'use "smho.dta", clear',
      "matrix P = (505345, 37978, 13066, 9573, 10077)",
      "svyset [pw=wt], strata(hosptype) regress(eoycnt i.hosptype#c.beds, noconstant totals(P, copy))",
      "svy: mean exptotal",
      'display "LIN_B=" %16.10g _b[exptotal]',
      'display "LIN_SE=" %16.10g _se[exptotal]',
      'display "LIN_POP=" %16.10g e(N_pop)',
      "svyset [pw=wt], strata(hosptype) rake(eoycnt i.hosptype#c.beds, noconstant totals(eoycnt=505345 1.hosptype#c.beds=37978 2.hosptype#c.beds=13066 3.hosptype#c.beds=9573 5.hosptype#c.beds=10077))",
      "svy: mean exptotal",
      'display "RAKE_B=" %16.10g _b[exptotal]',
      'display "RAKE_SE=" %16.10g _se[exptotal]',
      'display "RAKE_POP=" %16.10g e(N_pop)'
    ),
    data = "smho"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LIN_B", r_lin$mean, tol = 1e-5)
  expect_manual_num_approx(res, "LIN_SE", r_lin$se, tol = 1e-5)
  expect_manual_num_approx(res, "LIN_POP", r_lin$pop, tol = 1e-4)
  expect_manual_num_approx(res, "RAKE_B", r_rake$mean, tol = 1e-4)
  expect_manual_num_approx(res, "RAKE_SE", r_rake$se, tol = 1e-4)
  expect_manual_num_approx(res, "RAKE_POP", r_rake$pop, tol = 1e-3)
})
