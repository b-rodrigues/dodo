# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtfrontier postestimation
# https://www.stata.com/manuals/xtxtfrontierpostestimation.pdf
#
# Example 1 tests constant returns to scale after xtfrontier, tvd on xtfrontier1:
#   test lnmachines + lnworkers = 1    -> chi2(1) = 331.55, Prob > chi2 = 0.0000
#   lincom lnmachines + lnworkers      -> .5849967 (.0227918), z = 25.67
# Additional tests exercise predict (xb, stdp, u, m, te) with an R oracle
# verification for the time-invariant model (noting the manual PDF typo that
# writes -mu_tilde instead of mu_tilde for M(u|eps)), margins (xb default and
# rejection of stdp/u/m/te), estat ic, estat summarize, estat vce, estimates,
# and lrtest comparing ti against tvd.

test_that("xtfrontier postestimation: example 1 test and lincom for constant returns to scale", {
  res <- run_manual_example(
    c(
      'use "xtfrontier1.dta", clear',
      "xtfrontier lnwidgets lnmachines lnworkers, tvd",
      'display "TEST_START"',
      "test lnmachines + lnworkers = 1",
      'display "TEST_CHI2=" r(chi2)',
      'display "TEST_DF=" r(df)',
      'display "TEST_P=" r(p)',
      'display "LINCOM_START"',
      "lincom lnmachines + lnworkers",
      'display "LINCOM_EST=" r(estimate)',
      'display "LINCOM_SE=" r(se)',
      'display "LINCOM_Z=" r(z)',
      'display "EX1_END"'
    ),
    data = "xtfrontier1"
  )

  expect_identical(res$status, 0L, info = res$output)

  st <- manual_section(res, "TEST_START", "LINCOM_START")
  expect_manual_output_match(st, "\\(\\s*1\\)\\s*\\[lnwidgets\\]lnmachines\\s*\\+\\s*\\[lnwidgets\\]lnworkers\\s*=\\s*1")
  expect_manual_output_match(st, "chi2\\(\\s*1\\)\\s*=\\s*331\\.55")
  expect_manual_output_match(st, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "TEST_CHI2", 331.55, tol = 1e-2)
  expect_manual_num_approx(res, "TEST_DF", 1, tol = 1e-6)
  expect_manual_num_approx(res, "TEST_P", 0.0000, tol = 1e-4)

  sl <- manual_section(res, "LINCOM_START", "EX1_END")
  expect_manual_output_match(sl, "\\(\\s*1\\)\\s*\\[lnwidgets\\]lnmachines\\s*\\+\\s*\\[lnwidgets\\]lnworkers\\s*=\\s*0")
  expect_manual_row_approx(sl, "^\\s*\\(1\\)\\s*[|│]?", c(.5849967, .0227918, 25.67, 0.000, .5403256, .6296677),
                           tol = c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4), label = "lincom crs")
  expect_manual_num_approx(res, "LINCOM_EST", .5849967, tol = 1e-4)
  expect_manual_num_approx(res, "LINCOM_SE", .0227918, tol = 1e-4)
  expect_manual_num_approx(res, "LINCOM_Z", 25.67, tol = 1e-2)
})

test_that("xtfrontier postestimation: predict xb, stdp, u, m, te on ti and tvd", {
  res <- run_manual_example(
    c(
      'use "xtfrontier1.dta", clear',
      "xtfrontier lnwidgets lnmachines lnworkers, ti",
      "predict double ti_def",
      "predict double ti_xb, xb",
      "predict double ti_stdp, stdp",
      "predict double ti_u, u",
      "predict double ti_m, m",
      "predict double ti_te, te",
      "gen double diff_def = abs(ti_def - ti_xb)",
      "quietly summarize diff_def",
      'display "TI_DIFF_DEF_MAX=" r(max)',
      'save "out_ti.dta", replace',
      'use "xtfrontier1.dta", clear',
      "xtfrontier lnwidgets lnmachines lnworkers, tvd",
      "predict double tvd_xb, xb",
      "predict double tvd_stdp, stdp",
      "predict double tvd_u, u",
      "predict double tvd_m, m",
      "predict double tvd_te, te",
      "quietly summarize tvd_stdp",
      'display "TVD_STDP_MIN=" r(min)',
      "quietly summarize tvd_u",
      'display "TVD_U_MIN=" r(min)',
      "quietly summarize tvd_m",
      'display "TVD_M_MIN=" r(min)',
      "quietly summarize tvd_te",
      'display "TVD_TE_MIN=" r(min)',
      'display "TVD_TE_MAX=" r(max)',
      'save "out_tvd.dta", replace'
    ),
    data = "xtfrontier1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "TI_DIFF_DEF_MAX", 0, tol = 1e-10)
  expect_true(manual_num(res, "TVD_STDP_MIN") > 0)
  expect_true(manual_num(res, "TVD_U_MIN") >= 0)
  expect_true(manual_num(res, "TVD_M_MIN") >= 0)
  expect_true(manual_num(res, "TVD_TE_MIN") > 0 && manual_num(res, "TVD_TE_MAX") <= 1)

  # Verify ti predictions against Battese-Coelli formulas using the manual's printed estimates.
  out_ti <- haven::read_dta(file.path(res$workdir, "out_ti.dta"))
  b_m <- 0.2904551
  b_w <- 0.2943333
  b_c <- 3.030983
  mu <- 1.125667
  sig_u2 <- 3.139822
  sig_v2 <- 1.005496

  xb_ref <- b_c + b_m * out_ti$lnmachines + b_w * out_ti$lnworkers
  eps <- out_ti$lnwidgets - xb_ref
  sum_eps <- ave(eps, out_ti$id, FUN = sum)
  Ti <- ave(eps, out_ti$id, FUN = length)
  denom <- sig_v2 + Ti * sig_u2
  mu_tilde <- (mu * sig_v2 - sum_eps * sig_u2) / denom
  sig_tilde <- sqrt((sig_v2 * sig_u2) / denom)
  z <- -mu_tilde / sig_tilde
  u_ref <- mu_tilde + sig_tilde * dnorm(z) / pnorm(z, lower.tail = FALSE)
  # Mode of truncated normal N+(mu_tilde, sig_tilde^2) is max(0, mu_tilde);
  # note the Stata 19 PDF prints a minus sign typo (-mu_tilde).
  m_ref <- pmax(0, mu_tilde)
  te_ref <- (pnorm(sig_tilde + z, lower.tail = FALSE) / pnorm(z, lower.tail = FALSE)) *
    exp(-mu_tilde + 0.5 * sig_tilde^2)

  expect_equal(as.numeric(out_ti$ti_xb), as.numeric(xb_ref), tolerance = 1e-4)
  expect_equal(as.numeric(out_ti$ti_u), as.numeric(u_ref), tolerance = 1e-3)
  expect_equal(as.numeric(out_ti$ti_m), as.numeric(m_ref), tolerance = 1e-3)
  expect_equal(as.numeric(out_ti$ti_te), as.numeric(te_ref), tolerance = 1e-3)
  expect_true(all(out_ti$ti_stdp > 0 & is.finite(out_ti$ti_stdp)))

  # Verify tvd technical efficiency at each panel's final period (eta_it = 1) matches the formula.
  out_tvd <- haven::read_dta(file.path(res$workdir, "out_tvd.dta"))
  b_m2 <- 0.2907555
  b_w2 <- 0.2942412
  b_c2 <- 3.028939
  mu2 <- 1.110831
  eta2 <- 0.0016764
  sig_u2_2 <- 3.093563
  sig_v2_2 <- 1.005356
  xb2 <- b_c2 + b_m2 * out_tvd$lnmachines + b_w2 * out_tvd$lnworkers
  eps2 <- out_tvd$lnwidgets - xb2
  Tmax <- ave(out_tvd$t, out_tvd$id, FUN = max)
  eta_it <- exp(-eta2 * (out_tvd$t - Tmax))
  sum_ee <- ave(eta_it * eps2, out_tvd$id, FUN = sum)
  sum_e2 <- ave(eta_it^2, out_tvd$id, FUN = sum)
  denom2 <- sig_v2_2 + sum_e2 * sig_u2_2
  mu_t2 <- (mu2 * sig_v2_2 - sum_ee * sig_u2_2) / denom2
  sig_t2 <- sqrt((sig_v2_2 * sig_u2_2) / denom2)
  z2 <- -mu_t2 / sig_t2
  te2_ref <- (pnorm(eta_it * sig_t2 + z2, lower.tail = FALSE) / pnorm(z2, lower.tail = FALSE)) *
    exp(-eta_it * mu_t2 + 0.5 * (eta_it^2) * (sig_t2^2))

  expect_equal(as.numeric(out_tvd$tvd_xb), as.numeric(xb2), tolerance = 1e-4)
  expect_equal(as.numeric(out_tvd$tvd_te), as.numeric(te2_ref), tolerance = 1e-3)
})

test_that("xtfrontier postestimation: margins, estat ic/summarize/vce, estimates, and lrtest", {
  res <- run_manual_example(
    c(
      'use "xtfrontier1.dta", clear',
      "xtfrontier lnwidgets lnmachines lnworkers, ti",
      "estimates store m_ti",
      "xtfrontier lnwidgets lnmachines lnworkers, tvd",
      "estimates store m_tvd",
      'display "MARGINS_START"',
      "margins",
      'display "MARGINS_XB_START"',
      "margins, predict(xb)",
      "capture noisily margins, predict(stdp)",
      'display "MARGINS_STDP_RC=" _rc',
      "capture noisily margins, predict(u)",
      'display "MARGINS_U_RC=" _rc',
      "capture noisily margins, predict(m)",
      'display "MARGINS_M_RC=" _rc',
      "capture noisily margins, predict(te)",
      'display "MARGINS_TE_RC=" _rc',
      'display "EIC_START"',
      "estat ic",
      'display "ESUM_START"',
      "estat summarize",
      'display "EVCE_START"',
      "estat vce",
      'display "LR_START"',
      "lrtest m_ti m_tvd",
      'display "LR_CHI2=" r(chi2)',
      'display "LR_DF=" r(df)',
      'display "EST_START"',
      "estimates table m_ti m_tvd",
      'display "ALL_END"'
    ),
    data = "xtfrontier1"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "MARGINS_START", "MARGINS_XB_START")
  m2 <- manual_section(res, "MARGINS_XB_START", "EIC_START")
  expect_manual_output_match(m1, "_cons\\s*[|│]?\\s+-?\\d+\\.\\d+")
  expect_manual_output_match(m2, "_cons\\s*[|│]?\\s+-?\\d+\\.\\d+")
  expect_true(is.finite(manual_num(res, "MARGINS_STDP_RC")) && manual_num(res, "MARGINS_STDP_RC") != 0)
  expect_true(is.finite(manual_num(res, "MARGINS_U_RC")) && manual_num(res, "MARGINS_U_RC") != 0)
  expect_true(is.finite(manual_num(res, "MARGINS_M_RC")) && manual_num(res, "MARGINS_M_RC") != 0)
  expect_true(is.finite(manual_num(res, "MARGINS_TE_RC")) && manual_num(res, "MARGINS_TE_RC") != 0)

  # AIC = 2*7 - 2*(-1472.5289) = 2959.0578; BIC = 7*ln(948) - 2*(-1472.5289) = 2993.0384.
  # xtfrontier does not store e(ll_0), so ll(null) displays as '.' (5 numeric columns).
  eic <- manual_section(res, "EIC_START", "ESUM_START")
  expect_manual_row_approx(eic, "^\\s*m_tvd\\s*[|│]?", c(948, -1472.5289, 7, 2959.058, 2993.038),
                           tol = c(1e-6, 1e-3, 1e-6, 1e-2, 1e-2), label = "estat ic tvd")

  expect_manual_output_match(manual_section(res, "ESUM_START", "EVCE_START"), "lnmachines")
  expect_manual_output_match(manual_section(res, "EVCE_START", "LR_START"), "Covariance matrix of coefficients")

  # LR stat = 2 * (-1472.5289 - (-1472.6069)) = 0.156, df = 1.
  expect_manual_num_approx(res, "LR_CHI2", 2 * (-1472.5289 - (-1472.6069)), tol = 1e-2)
  expect_manual_num_approx(res, "LR_DF", 1, tol = 1e-6)

  etab <- manual_section(res, "EST_START", "ALL_END")
  expect_manual_output_match(etab, "m_ti")
  expect_manual_output_match(etab, "m_tvd")
})
