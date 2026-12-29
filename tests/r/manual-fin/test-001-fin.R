# Stata 19 Financial Statistics Reference Manual — fin
# https://www.stata.com/manuals/finfin.pdf
#
# Full workflow: returns & data management, portfolio construction, portfolio
# summaries, CAPM & GRS test, Fama-MacBeth regression, VaR, ARMA model selection
# & out-of-sample MSE, ARCH LM test & GARCH(1,1), forecasting with simulation
# and twoway rarea plot, VAR(2), and business calendar management with stocks.dta.

test_that("fin manual 001: returns, portfolios, summaries, CAPM, FMB, and VaR workflow", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "describe datestr-wgt",
      "tsreport",
      'tsline sp500, title("S&P 500")',
      'graph export "sp500.svg", replace',
      "finreturns sp500, simple(rmkt) multiply(100)",
      "summarize rmkt",
      'tsline rmkt, yline(0) title("Monthly S&P 500 return")',
      'graph export "rmkt.svg", replace',
      "finreturns acme-tks, simple(r_) multiply(100) nopreview",
      "describe r_acme-r_tyr",
      'display "SUMM_ASSETS"',
      "finsummarize r_acme-r_tyr",
      'display "PORT_EQUAL"',
      'finportfolio equal r_acme-r_tks, generate(p1, label("Equal"))',
      'display "PORT_MINVAR"',
      'finportfolio minvariance r_acme-r_tks, target(0.67) generate(p2, label("MinVar"))',
      'display "PORT_NOSHORT"',
      'finportfolio minvariance r_acme-r_tks, target(0.67) noshort generate(p3, label("NoShort"))',
      'display "PORT_MAXSHARPE"',
      'finportfolio maxsharpe r_acme-r_tks, noshort gamma(0.001) generate(p4, label("MaxSharpe"))',
      'display "SUMM_PORT1"',
      "finsummarize p*",
      'display "SUMM_PORT2"',
      "finsummarize p*, benchmark(rmkt)",
      'display "LOG_RETURNS"',
      "finreturns sp500, log(lnr_mkt) multiply(100)",
      "finreturns acme-tks, log(lnr_) multiply(100) nopreview",
      "generate double rf = 100 * ln(1+fedfunds/100)/12",
      'display "CAPM_SEC"',
      "finregress capm lnr_acme-lnr_tyr = lnr_mkt, rfrate(rf) adjust",
      'display "GRS_SEC"',
      "estat grstest, finite",
      'display "FMB_SEC"',
      "finregress fmb lnr_acme-lnr_tks = lnr_mkt, rfrate(rf) adjust",
      'display "VAR_SEC"',
      "finvalrisk p*, percentiles(1)"
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  # tsreport
  expect_manual_output_match(res, "Time variable:\\s+datem")
  expect_manual_output_match(res, "Starting period\\s+=\\s+1955m1")
  expect_manual_output_match(res, "Ending period\\s+=\\s+2019m12")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+780")
  expect_manual_output_match(res, "Number of gaps\\s+=\\s+0")

  # Graphs
  expect_manual_plot_saved(res, "sp500.svg")
  expect_manual_plot_saved(res, "rmkt.svg")

  # finreturns sp500, simple(rmkt) multiply(100)
  expect_manual_output_match(res, "\\(all returns multiplied by 100\\)")
  expect_manual_output_match(res, "Simple returns generated for variable sp500:")
  expect_manual_row_approx(res, "^\\s*2\\.\\s+1955m2\\s+", c(36.79, 3.3426966), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*10\\.\\s+1955m10\\s+", c(42.11, -5.0293189), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*rmkt\\s+", c(779, 0.6387889, 3.458349, -20.39114, 12.02171), tol = 1e-4)

  # finsummarize r_acme-r_tyr
  sa <- manual_section(res, "SUMM_ASSETS", "PORT_EQUAL")
  expect_manual_row_approx(sa, "^\\s*ACME\\s+", c(0.4517, 1.1856, 0.3810), tol = 1e-4)
  expect_manual_row_approx(sa, "^\\s*BAT\\s+", c(0.9052, 5.4073, 0.1674), tol = 1e-4)
  expect_manual_row_approx(sa, "^\\s*IRON\\s+", c(1.0214, 6.5625, 0.1556), tol = 1e-4)
  expect_manual_row_approx(sa, "^\\s*DUNE\\s+", c(1.0593, 6.6088, 0.1603), tol = 1e-4)
  expect_manual_row_approx(sa, "^\\s*TYR\\s+", c(0.7028, 3.9642, 0.1773), tol = 1e-4)

  # finportfolio equal
  pe <- manual_section(res, "PORT_EQUAL", "PORT_MINVAR")
  expect_manual_output_match(pe, "Equally weighted portfolio")
  expect_manual_output_match(pe, "Portfolio return\\s+=\\s+0\\.6697")
  expect_manual_output_match(pe, "Portfolio std\\. dev\\.\\s+=\\s+2\\.7483")
  expect_manual_output_match(pe, "Sharpe ratio\\s+=\\s+0\\.2437")

  # finportfolio minvariance target(0.67)
  pm <- manual_section(res, "PORT_MINVAR", "PORT_NOSHORT")
  expect_manual_output_match(pm, "Minimum variance portfolio with fixed return")
  expect_manual_row_approx(pm, "^\\s*ACME\\s+", c(0.0234078), tol = 1e-4)
  expect_manual_row_approx(pm, "^\\s*GOA\\s+", c(0.5820644), tol = 1e-4)
  expect_manual_output_match(pm, "Portfolio return\\s+=\\s+0\\.6700 \\(fixed return\\)")
  expect_manual_output_match(pm, "Portfolio std\\. dev\\.\\s+=\\s+1\\.0311")
  expect_manual_output_match(pm, "Sharpe ratio\\s+=\\s+0\\.6498")

  # finportfolio minvariance target(0.67) noshort
  pn <- manual_section(res, "PORT_NOSHORT", "PORT_MAXSHARPE")
  expect_manual_output_match(pn, "Short selling not allowed")
  expect_manual_row_approx(pn, "^\\s*GOA\\s+", c(0.5966434), tol = 1e-3)
  expect_manual_row_approx(pn, "^\\s*DUNE\\s+", c(0.1363128), tol = 1e-3)
  expect_manual_output_match(pn, "Portfolio std\\. dev\\.\\s+=\\s+1\\.2285")
  expect_manual_output_match(pn, "Sharpe ratio\\s+=\\s+0\\.5454")

  # finportfolio maxsharpe noshort gamma(0.001)
  ps <- manual_section(res, "PORT_MAXSHARPE", "SUMM_PORT1")
  expect_manual_output_match(ps, "Maximum Sharpe ratio portfolio")
  expect_manual_row_approx(ps, "^\\s*GOA\\s+", c(0.281921), tol = 2e-3)
  expect_manual_row_approx(ps, "^\\s*SPA\\s+", c(0.1879825), tol = 2e-3)
  expect_manual_output_match(ps, "Portfolio return\\s+=\\s+0\\.4817")
  expect_manual_output_match(ps, "Portfolio std\\. dev\\.\\s+=\\s+0\\.5458")
  expect_manual_output_match(ps, "Sharpe ratio\\s+=\\s+0\\.8826")

  # finsummarize p*, benchmark(rmkt)
  sp2 <- manual_section(res, "SUMM_PORT2", "LOG_RETURNS")
  expect_manual_row_approx(sp2, "^\\s*Equal\\s+", c(0.6697, 2.7483, 0.2437, 0.8563, 0.1701, 0.7820), tol = 5e-4)
  expect_manual_row_approx(sp2, "^\\s*MinVar\\s+", c(0.6700, 1.0311, 0.6498, 7.8706, 0.6156, 0.0851), tol = 5e-3)
  expect_manual_row_approx(sp2, "^\\s*NoShort\\s+", c(0.6700, 1.2285, 0.5454, 4.9402, 0.5834, 0.1356), tol = 5e-3)
  expect_manual_row_approx(sp2, "^\\s*MaxSharpe\\s+", c(0.4817, 0.5458, 0.8826, 12.0049, 0.4561, 0.0401), tol = 5e-2)

  # CAPM & GRS
  grs <- manual_section(res, "GRS_SEC", "FMB_SEC")
  expect_manual_output_match(grs, "F\\(5,\\s*773\\)\\s*=\\s*1\\.321")
  expect_manual_output_match(grs, "Prob\\s*>\\s*F\\s*=\\s*0\\.2532")

  # FMB
  fmb <- manual_section(res, "FMB_SEC", "VAR_SEC")
  expect_manual_row_approx(fmb, "^\\s*lnr_mkt\\s+", c(0.1886384, 0.1270712, 1.48, 0.138, -0.0604165, 0.4376934), tol = 1e-4)
  expect_manual_row_approx(fmb, "^\\s*_cons\\s+", c(0.06874, 0.0159916, 4.30, 0.000, 0.0373971, 0.1000829), tol = 1e-4)

  # finvalrisk p*, percentiles(1)
  vr <- manual_section(res, "VAR_SEC")
  expect_manual_row_approx(vr, "^\\s*Equal\\s+", c(-8.405127, -5.723881), tol = 1e-4)
  expect_manual_row_approx(vr, "^\\s*MinVar\\s+", c(-1.831169, -1.728795), tol = 5e-4)
  expect_manual_row_approx(vr, "^\\s*NoShort\\s+", c(-2.272815, -2.187996), tol = 5e-3)
  expect_manual_row_approx(vr, "^\\s*MaxSharpe\\s+", c(-0.7692161, -0.787994), tol = 5e-3)
})

test_that("fin manual 001: ARMA selection, out-of-sample MSE, ARCH LM, GARCH(1,1), forecast, VAR", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns sp500, log(lnr_mkt) multiply(100)",
      "generate double rf = 100 * ln(1+fedfunds/100)/12",
      'display "ARIMASOC_SEC"',
      "arimasoc lnr_mkt, maxar(6) maxma(1)",
      'display "ARIMA6_SEC"',
      "arima lnr_mkt, ar(1/6)",
      "estimates store armamodel",
      "generate insample = (datem < tm(2000m1))",
      "arima lnr_mkt if insample",
      "predict double ar0",
      "generate double mse0 = (lnr_mkt - ar0)^2",
      "arima lnr_mkt if insample, ar(1)",
      "predict double ar1",
      "generate double mse1 = (lnr_mkt - ar1)^2",
      "arima lnr_mkt if insample, ar(1/2)",
      "predict double ar2",
      # Note: finfin.pdf p. 21 has a typo `ar1` in the snippet text; printed table uses `ar2`.
      "generate double mse2 = (lnr_mkt - ar2)^2",
      "arima lnr_mkt if insample, ar(1/3)",
      "predict double ar3",
      "generate double mse3 = (lnr_mkt - ar3)^2",
      "arima lnr_mkt if insample, ar(1/4)",
      "predict double ar4",
      "generate double mse4 = (lnr_mkt - ar4)^2",
      "arima lnr_mkt if insample, ar(1/5)",
      "predict double ar5",
      "generate double mse5 = (lnr_mkt - ar5)^2",
      "arima lnr_mkt if insample, ar(1/6)",
      "predict double ar6",
      "generate double mse6 = (lnr_mkt - ar6)^2",
      'display "MSE_IN"',
      "summarize mse* if insample",
      'display "MSE_OUT"',
      "summarize mse* if !insample",
      'display "ARCHLM_SEC"',
      "regress lnr_mkt L(1/6).lnr_mkt",
      "estat archlm, lag(1/6)",
      'display "ARCH_SEC"',
      "arch lnr_mkt, ar(1/6) arch(1) garch(1)",
      'display "FC_SEC"',
      "tsappend, add(6)",
      "forecast create arimafc",
      "forecast estimates armamodel",
      "set seed 12345",
      "forecast solve, prefix(arma_) begin(tm(2020m1)) simulate(betas errors, statistic(stddev, prefix(sd_)) reps(100))",
      "generate lnr_mkt_up = arma_lnr_mkt + invnormal(0.975) * sd_lnr_mkt",
      "generate lnr_mkt_dn = arma_lnr_mkt + invnormal(0.025) * sd_lnr_mkt",
      'twoway (rarea lnr_mkt_dn lnr_mkt_up datem if tin(2019m1,), color(stblue%20)) (connected arma_lnr_mkt datem if tin(2019m1,)) (connected lnr_mkt datem if tin(2019m1, )), legend(label(1 "95% CI")) legend(label(2 "Forecast")) legend(label(3 "Actual")) legend(order(3 2 1)) ytitle("Monthly return") title("Market return and AR(6) forecast") yline(0)',
      'graph export "ar6_forecast.svg", replace',
      'save "fc_out.dta", replace',
      'display "VAR_SEC"',
      "var lnr_mkt rf if datem <= tm(2019m12)",
      'display "VAR_DFK_LUT"',
      "var lnr_mkt rf if datem <= tm(2019m12), dfk lutstats"
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  # arimasoc
  asoc <- manual_section(res, "ARIMASOC_SEC", "ARIMA6_SEC")
  expect_manual_row_approx(asoc, "^\\s*ARMA\\(0,0\\)\\s+", c(-2079.026, 2, 4162.052, 4171.368, 4165.635), tol = 0.05)
  expect_manual_row_approx(asoc, "^\\s*ARMA\\(0,1\\)\\s+", c(-2054.852, 3, 4115.703, 4129.677, 4121.078), tol = 0.05)
  expect_manual_row_approx(asoc, "^\\s*ARMA\\(6,0\\)\\s+", c(-2044.992, 8, 4105.983, 4143.247, 4120.316), tol = 0.05)
  expect_manual_output_match(asoc, "Selected \\(min\\) AIC:\\s+ARMA\\(6,0\\)")
  expect_manual_output_match(asoc, "Selected \\(min\\) BIC:\\s+ARMA\\(0,1\\)")
  expect_manual_output_match(asoc, "Selected \\(min\\) HQIC:\\s+ARMA\\(6,0\\)")

  # arima AR(6)
  ar6 <- manual_section(res, "ARIMA6_SEC", "MSE_IN")
  expect_manual_output_match(ar6, "Log likelihood\\s*=\\s*-2044\\.99")
  expect_manual_row_approx(ar6, "^\\s*_cons\\s+", c(0.5761579), tol = 5e-3)
  expect_manual_row_approx(ar6, "^\\s*L1\\.\\s+", c(0.257773), tol = 5e-3)
  expect_manual_row_approx(ar6, "^\\s*L6\\.\\s+", c(-0.129245), tol = 5e-3)
  expect_manual_row_approx(ar6, "^\\s*/sigma\\s+", c(3.34029), tol = 5e-3)

  # Out-of-sample MSE
  mse_in <- manual_section(res, "MSE_IN", "MSE_OUT")
  expect_manual_row_approx(mse_in, "^\\s*mse0\\s+", c(539, 11.5329), tol = 0.05)
  expect_manual_row_approx(mse_in, "^\\s*mse1\\s+", c(539, 10.86623), tol = 0.05)
  expect_manual_row_approx(mse_in, "^\\s*mse2\\s+", c(539, 10.83973), tol = 0.05)
  expect_manual_row_approx(mse_in, "^\\s*mse6\\s+", c(539, 10.68633), tol = 0.05)

  mse_out <- manual_section(res, "MSE_OUT", "ARCHLM_SEC")
  expect_manual_row_approx(mse_out, "^\\s*mse0\\s+", c(240, 13.67175), tol = 0.05)
  expect_manual_row_approx(mse_out, "^\\s*mse1\\s+", c(240, 12.91045), tol = 0.05)
  expect_manual_row_approx(mse_out, "^\\s*mse2\\s+", c(240, 12.86826), tol = 0.05)
  expect_manual_row_approx(mse_out, "^\\s*mse6\\s+", c(240, 12.35502), tol = 0.05)

  # estat archlm
  alm <- manual_section(res, "ARCHLM_SEC", "ARCH_SEC")
  expect_manual_row_approx(alm, "^\\s*1\\s+", c(4.771, 1, 0.0289), tol = 5e-3)
  expect_manual_row_approx(alm, "^\\s*2\\s+", c(5.012, 2, 0.0816), tol = 5e-3)
  expect_manual_row_approx(alm, "^\\s*6\\s+", c(24.327, 6, 0.0005), tol = 5e-3)

  # arch AR(1/6) GARCH(1,1)
  arc <- manual_section(res, "ARCH_SEC", "FC_SEC")
  expect_manual_output_match(arc, "Log likelihood\\s*=\\s*-2019\\.0")
  expect_manual_row_approx(arc, "^\\s*L1\\.\\s+", c(0.2211217), tol = 0.01)

  # forecast & graph
  fc <- manual_section(res, "FC_SEC", "VAR_SEC")
  expect_manual_output_match(fc, "Starting period:\\s+2020m1")
  expect_manual_output_match(fc, "Ending period:\\s+2020m6")
  expect_manual_output_match(fc, "Forecast 1 variable spanning 6 periods\\.")
  expect_manual_plot_saved(res, "ar6_forecast.svg")

  # var lnr_mkt rf
  vs <- manual_section(res, "VAR_SEC", "VAR_DFK_LUT")
  expect_manual_output_match(vs, "Number of obs\\s*=\\s*777")
  expect_manual_output_match(vs, "Log likelihood\\s*=\\s*-516\\.1938")
  expect_manual_output_match(vs, "AIC\\s*=\\s*1\\.354424")
  expect_manual_output_match(vs, "HQIC\\s*=\\s*1\\.377473")
  expect_manual_output_match(vs, "SBIC\\s*=\\s*1\\.41434")
  expect_manual_row_approx(vs, "^\\s*lnr_mkt\\s+", c(5, 3.37616, 0.0717, 59.99281, 0.0000), tol = 1e-3)
  expect_manual_row_approx(vs, "^\\s*rf\\s+", c(5, 0.033964, 0.9855, 52702.85, 0.0000), tol = 1e-2)
  expect_manual_row_approx(vs, "^\\s*L1\\.\\s+", c(0.2397095, 0.0357808, 6.70, 0.000), tol = 1e-4)

  # Independent R oracles: stats::arima, FinTS::ArchTest, oracle_archlm, vars::VAR / VARselect
  df <- load_finex()
  lnr_mkt <- oracle_finreturns(df$sp500, "log", mult = 100)[-1]
  rf <- (100 * log(1 + as.numeric(df$fedfunds) / 100) / 12)[-1]
  fit_ar6 <- stats::arima(lnr_mkt, order = c(6, 0, 0), method = "ML")
  expect_manual_row_approx(ar6, "^\\s*_cons\\s+", c(unname(stats::coef(fit_ar6)["intercept"])), tol = 5e-3)
  expect_manual_row_approx(ar6, "^\\s*L1\\.\\s+", c(unname(stats::coef(fit_ar6)["ar1"])), tol = 5e-3)
  expect_manual_row_approx(ar6, "^\\s*L6\\.\\s+", c(unname(stats::coef(fit_ar6)["ar6"])), tol = 5e-3)
  expect_manual_row_approx(ar6, "^\\s*/sigma\\s+", c(sqrt(fit_ar6$sigma2)), tol = 5e-3)
  expect_equal(as.numeric(stats::logLik(fit_ar6)), -2044.992, tolerance = 0.05)

  fc_df <- haven::read_dta(file.path(res$workdir, "fc_out.dta"))
  fc_pred <- as.numeric(stats::predict(fit_ar6, n.ahead = 6)$pred)
  expect_equal(as.numeric(fc_df$arma_lnr_mkt[(nrow(fc_df) - 5L):nrow(fc_df)]), fc_pred, tolerance = 5e-3)

  # Out-of-sample AR(0,1,2,6) MSEs via stats::arima on insample + Kalman filtering on !insample
  ins <- as.numeric(df$datem[-1]) < as.numeric(fc_df$datem[541])
  for (p in c(0L, 1L, 2L, 6L)) {
    fp <- stats::arima(lnr_mkt[ins], order = c(p, 0, 0), method = "ML")
    kf <- stats::arima(lnr_mkt, order = c(p, 0, 0), fixed = unname(stats::coef(fp)), transform.pars = FALSE)
    mse_o <- mean(as.numeric(stats::residuals(kf))[!ins]^2)
    expect_manual_row_approx(mse_out, paste0("^\\s*mse", p, "\\s+"), c(240, mse_o), tol = 0.05)
  }

  # FinTS::ArchTest(demean = FALSE) and oracle_archlm
  tn <- length(lnr_mkt)
  xl <- sapply(1:6, function(k) lnr_mkt[(7 - k):(tn - k)])
  e_ar6 <- stats::residuals(stats::lm(lnr_mkt[7:tn] ~ xl))
  for (lag in c(1L, 2L, 6L)) {
    at <- FinTS::ArchTest(e_ar6, lags = lag, demean = FALSE)
    oa <- oracle_archlm(e_ar6, lag)
    expect_equal(unname(as.numeric(at$statistic)), oa$chi2, tolerance = 1e-6)
    expect_manual_row_approx(alm, paste0("^\\s*", lag, "\\s+"), c(unname(as.numeric(at$statistic)), lag, unname(as.numeric(at$p.value))), tol = 5e-3)
  }

  # vars::VAR & vars::VARselect (matches Stata dfk SEs and lutstats ICs)
  ymat <- cbind(lnr_mkt = lnr_mkt, rf = rf)
  vfit <- vars::VAR(ymat, p = 2, type = "const")
  vsel <- vars::VARselect(ymat, lag.max = 2)$criteria[, 2]
  expect_equal(as.numeric(stats::logLik(vfit)), -516.1938, tolerance = 1e-3)
  s_eq1 <- summary(vfit)$varresult$lnr_mkt
  s_eq2 <- summary(vfit)$varresult$rf
  expect_manual_row_approx(vs, "^\\s*lnr_mkt\\s+", c(5, s_eq1$sigma, s_eq1$r.squared), tol = 1e-3)
  expect_manual_row_approx(vs, "^\\s*rf\\s+", c(5, s_eq2$sigma, s_eq2$r.squared), tol = 1e-3)
  expect_manual_row_approx(vs, "^\\s*L1\\.\\s+", c(unname(stats::coef(vfit)$lnr_mkt[1, 1])), tol = 1e-5)

  # Stata's lutstats uses Lütkepohl's (2005) p*K^2 penalty (excluding intercepts),
  # whereas vars::VARselect includes the K intercepts in the penalty term.
  k_var <- 2
  t_var <- nrow(ymat) - 2
  vlut <- manual_section(res, "VAR_DFK_LUT")
  expect_manual_row_approx(vlut, "^\\s*L1\\.\\s+", c(unname(stats::coef(vfit)$lnr_mkt[1, 1:2])), tol = 1e-5)
  expect_manual_row_approx(vlut, "^.*AIC\\s*=\\s*", c(unname(vsel["AIC(n)"] - 2 * k_var / t_var)), tol = 1e-5)
  expect_manual_row_approx(vlut, "^.*HQIC\\s*=\\s*", c(unname(vsel["HQ(n)"] - 2 * log(log(t_var)) * k_var / t_var)), tol = 1e-5)
  expect_manual_row_approx(vlut, "^.*SBIC\\s*=\\s*", c(unname(vsel["SC(n)"] - log(t_var) * k_var / t_var)), tol = 1e-5)
})

test_that("fin manual 001: business calendar management with stocks.dta", {
  res <- run_manual_example(
    c(
      'use "stocks.dta", clear',
      "tsset date",
      'display "BEFORE_BCAL"',
      "tsreport",
      "list date toyota L.toyota in 1/10",
      "bcal webcopy stock, replace",
      'generate dateb = bofd("_stock", date)',
      "tsset dateb",
      "format dateb %tb_stock",
      'display "AFTER_BCAL"',
      "tsreport",
      "list date dateb toyota L.toyota in 1/10"
    ),
    data = "stocks"
  )

  expect_identical(res$status, 0L, info = res$output)
  before <- manual_section(res, "BEFORE_BCAL", "AFTER_BCAL")
  expect_manual_output_match(before, "Starting period\\s+=\\s+02jan2003")
  expect_manual_output_match(before, "Ending period\\s+=\\s+31dec2010")
  expect_manual_output_match(before, "Number of obs\\s+=\\s+2,015")
  expect_manual_output_match(before, "Number of gaps\\s+=\\s+433")

  after <- manual_section(res, "AFTER_BCAL")
  expect_manual_output_match(after, "Starting period\\s+=\\s+02jan2003")
  expect_manual_output_match(after, "Ending period\\s+=\\s+31dec2010")
  expect_manual_output_match(after, "Number of obs\\s+=\\s+2,015")
  expect_manual_output_match(after, "Number of gaps\\s+=\\s+0")
  expect_manual_output_match(after, "06jan2003\\s+06jan2003\\s+\\.0199587\\s+\\.0048201")
  expect_manual_output_match(after, "13jan2003\\s+13jan2003\\s+\\.0016935\\s+-\\.0093722")

  # Independent R check against stocks.dta
  st <- haven::read_dta(manual_data_path("stocks"))
  expect_equal(sum(diff(as.numeric(st$date)) > 1), 433L)
  idx_06 <- which(as.Date(st$date) == as.Date("2003-01-06"))
  idx_13 <- which(as.Date(st$date) == as.Date("2003-01-13"))
  expect_equal(as.numeric(st$toyota[idx_06 - 1L]), 0.0048201, tolerance = 1e-6)
  expect_equal(as.numeric(st$toyota[idx_13 - 1L]), -0.0093722, tolerance = 1e-6)
})
