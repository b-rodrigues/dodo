# Stata 19 Financial Statistics Reference Manual — finvalrisk
# https://www.stata.com/manuals/finfinvalrisk.pdf
#
# Examples 1-8: historical return distribution & histogram, normal-based VaR &
# histogram, multiple assets/percentiles, ARIMA AR(2) VaR, EWMA(0.95) VaR,
# ARCH(1,1)+AR(1) VaR & tsline graph, ARCH GED (estimated and fixed shape),
# plus levels(), altdef, novarlabel, Student-t errors, error checks, r()
# stored results, and independent R oracles.

test_that("finvalrisk manual 009: examples 1-8 match Stata manual and R oracles", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns acme-tks, simple(r_) multiply(100)",
      'display "EX1_SUM"',
      "summarize r_aaa, detail",
      'histogram r_aaa, title("Histogram of returns") xline(-3.032) xlabel(-10 -5 -3.03 0 5 10) color(stblue%20)',
      'graph export "hist_ex1.svg", replace',
      'histogram r_aaa, title("Histogram of returns") normal color(stblue%20)',
      'graph export "hist_ex2.svg", replace',
      'display "EX2"',
      "finvalrisk r_aaa",
      'display "EX2_N=" %16.12g r(N)',
      'display "EX2_ALTDEF=" %16.12g r(altdef)',
      'display "EX2_PCT=" r(percentiles)',
      'display "EX3"',
      'finportfolio equal r_aaa-r_cph, generate(p1, label("Portfolio"))',
      "finvalrisk r_aaa-r_cph p1, percentiles(5 1)",
      'display "EX4_ARIMA"',
      "arima r_aaa, ar(1/2) nolog",
      'display "EX4_VR"',
      "finvalrisk r_aaa-r_cph p1, model(arima, ar(1/2))",
      'display "EX4_MODEL=" r(model)',
      'display "EX5_EWMA"',
      "finvalrisk r_aaa-r_cph p1, model(ewma 0.95)",
      'display "EX5_SHAPE=" %16.12g r(shape)',
      'display "EX6_ARCH"',
      "arch r_aaa, ar(1) arch(1) garch(1) nolog",
      "predict raaa_mean, xb",
      "predict raaa_variance, variance",
      'display "EX6_H1=" %16.12g raaa_variance[2]',
      'display "EX6_HMID=" %16.12g raaa_variance[390]',
      'display "EX6_HLAST=" %16.12g raaa_variance[780]',
      "generate raaa_VaR_arch = raaa_mean + invnormal(0.05) * sqrt(raaa_variance)",
      'label variable raaa_VaR_arch "5th percentile, ARCH VaR"',
      "generate raaa_VaR_hist = -3.03",
      'label variable raaa_VaR_hist "5th percentile, historical VaR"',
      'tsline r_aaa raaa_VaR_hist raaa_VaR_arch, legend(rows(1)) title("Returns and VaR percentile estimates")',
      'graph export "tsline_ex6.svg", replace',
      'display "EX6_VR"',
      "finvalrisk r_aaa-r_cph p1, model(arch, ar(1) arch(1) garch(1))",
      'display "EX7_GED"',
      "finvalrisk r_aaa-r_cph p1, model(arch, ar(1) arch(1) garch(1) distribution(ged)) percentiles(1)",
      'display "EX7_SHAPE=" %16.12g r(shape)',
      'display "EX8_GED12"',
      "finvalrisk r_aaa-r_cph p1, model(arch, ar(1) arch(1) garch(1) distribution(ged 1.2)) percentiles(1)",
      'display "EX8_SHAPE=" %16.12g r(shape)',
      'display "OPT_LEVELS"',
      "finvalrisk r_aaa, levels(90 95 99)",
      'display "LVL_STR=" r(levels)',
      'display "OPT_ALTDEF"',
      "finvalrisk r_aaa, altdef",
      'display "ALT_FLAG=" %16.12g r(altdef)',
      'display "OPT_T"',
      "finvalrisk r_aaa, model(arch, ar(1) arch(1) garch(1) distribution(t 6)) percentiles(1)",
      'display "T_SHAPE=" %16.12g r(shape)',
      'display "OPT_EWMA_EST"',
      "finvalrisk r_aaa, model(ewma)",
      'display "EWMA_EST_SHAPE=" %16.12g r(shape)',
      "capture finvalrisk r_aaa, percentiles(5) levels(95)",
      'display "ERR_BOTH_RC=" _rc'
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "hist_ex1.svg")
  expect_manual_plot_saved(res, "hist_ex2.svg")
  expect_manual_plot_saved(res, "tsline_ex6.svg")

  # Example 1 summarize detail
  e1s <- manual_section(res, "EX1_SUM", "EX2")
  expect_manual_output_match(e1s, "1%\\s+-5\\.246088")
  expect_manual_output_match(e1s, "5%\\s+-3\\.031731")
  expect_manual_output_match(e1s, "Mean\\s+\\.5583062")

  # Example 2
  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_output_match(e2, "Value-at-risk percentiles")
  expect_manual_output_match(e2, "Number of obs\\s*=\\s*779")
  expect_manual_row_approx(e2, "^\\s*AAA\\s+", c(-3.031731, -2.808562), tol = 1e-4)
  expect_equal(manual_num(res, "EX2_N"), 779)
  expect_equal(manual_num(res, "EX2_ALTDEF"), 0)

  # Example 3
  e3 <- manual_section(res, "EX3", "EX4_ARIMA")
  expect_manual_row_approx(e3, "^\\s*AAA\\s+", c(-3.031731, -2.808562), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*AFH\\s+", c(-3.629369, -3.287768), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*ARD\\s+", c(-2.758431, -2.796273), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*CPH\\s+", c(-2.991949, -3.005515), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*Portfolio\\s+", c(-2.366248, -2.178334), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*AAA\\s+", c(-5.246088, -4.203519), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*Portfolio\\s+", c(-4.672417, -3.280123), tol = 1e-4)

  # Example 4: arima + finvalrisk arima
  e4a <- manual_section(res, "EX4_ARIMA", "EX4_VR")
  expect_manual_output_match(e4a, "Log likelihood\\s*=\\s*-1647\\.84")
  expect_manual_row_approx(e4a, "^\\s*_cons\\s+", c(0.5579395), tol = 1e-3)
  expect_manual_row_approx(e4a, "^\\s*L1\\.\\s+", c(0.1951391), tol = 1e-3)
  expect_manual_row_approx(e4a, "^\\s*L2\\.\\s+", c(-0.0676834), tol = 1e-3)
  expect_manual_row_approx(e4a, "^\\s*/sigma\\s+", c(2.006473), tol = 1e-3)

  e4v <- manual_section(res, "EX4_VR", "EX5_EWMA")
  expect_manual_output_match(e4v, "Model:\\s+ARIMA")
  expect_manual_row_approx(e4v, "^\\s*AAA\\s+", c(-3.031731, -2.808562, -2.742248, -2.922465), tol = 5e-3)
  expect_manual_row_approx(e4v, "^\\s*Portfolio\\s+", c(-2.366248, -2.178334, -2.106934, -2.028872), tol = 5e-3)
  expect_manual_output_match(e4v, "One-step-ahead value at risk for 2020m1\\.")
  expect_equal(manual_tag(res, "EX4_MODEL"), "arima")

  # Example 5: EWMA 0.95
  e5 <- manual_section(res, "EX5_EWMA", "EX6_ARCH")
  expect_manual_output_match(e5, "Model:\\s+EWMA")
  expect_manual_output_match(e5, "Shape parameter\\s*=\\s*0\\.95")
  expect_manual_row_approx(e5, "^\\s*AAA\\s+", c(-3.031731, -2.808562, -2.92945, -2.431956), tol = 5e-3)
  expect_manual_row_approx(e5, "^\\s*AFH\\s+", c(-3.629369, -3.287768, -3.35059, -2.619925), tol = 5e-3)
  expect_manual_row_approx(e5, "^\\s*Portfolio\\s+", c(-2.366248, -2.178334, -2.277888, -1.991785), tol = 5e-3)
  expect_equal(manual_num(res, "EX5_SHAPE"), 0.95, tolerance = 1e-6)

  # Example 6: ARCH + VaR
  e6a <- manual_section(res, "EX6_ARCH", "EX6_VR")
  expect_manual_output_match(e6a, "Log likelihood\\s*=\\s*-1636\\.90")
  expect_manual_row_approx(e6a, "^\\s*_cons\\s+", c(0.5896113), tol = 1e-3)
  expect_manual_row_approx(e6a, "^\\s*L1\\.\\s+", c(0.1525666), tol = 2e-3)
  expect_manual_row_approx(e6a, "^\\s*L1\\.\\s+", c(0.0883585), tol = 2e-3)
  expect_manual_row_approx(e6a, "^\\s*L1\\.\\s+", c(0.8003264), tol = 5e-3)
  expect_manual_row_approx(e6a, "^\\s*_cons\\s+", c(0.4555743), tol = 1e-2)

  e6v <- manual_section(res, "EX6_VR", "EX7_GED")
  expect_manual_output_match(e6v, "Model:\\s+ARCH")
  expect_manual_row_approx(e6v, "^\\s*AAA\\s+", c(-3.031731, -2.808562, -2.701858, -2.433388), tol = 5e-3)
  expect_manual_row_approx(e6v, "^\\s*Portfolio\\s+", c(-2.366248, -2.178334, -2.048298, -1.665521), tol = 5e-3)

  # Example 7: ARCH GED estimated
  e7 <- manual_section(res, "EX7_GED", "EX8_GED12")
  expect_manual_output_match(e7, "Error family:\\s+Generalized error")
  expect_manual_output_match(e7, "Shape parameter\\s*=\\s*1\\.60")
  expect_manual_row_approx(e7, "^\\s*AAA\\s+", c(-5.246088, -4.203519, -4.344637, -3.953778), tol = 0.02)
  expect_manual_row_approx(e7, "^\\s*Portfolio\\s+", c(-4.672417, -3.280123, -3.434237, -3.003905), tol = 0.02)
  expect_equal(manual_num(res, "EX7_SHAPE"), 1.60, tolerance = 0.03)

  # Example 8: ARCH GED fixed 1.2
  e8 <- manual_section(res, "EX8_GED12", "OPT_LEVELS")
  expect_manual_output_match(e8, "Shape parameter\\s*=\\s*1\\.20")
  expect_manual_row_approx(e8, "^\\s*AAA\\s+", c(-5.246088, -4.203519, -4.794479, -4.403476), tol = 0.02)
  expect_manual_row_approx(e8, "^\\s*Portfolio\\s+", c(-4.672417, -3.280123, -3.63922, -3.222156), tol = 0.02)
  expect_equal(manual_num(res, "EX8_SHAPE"), 1.20, tolerance = 1e-6)

  expect_equal(manual_num(res, "ALT_FLAG"), 1)
  expect_equal(manual_num(res, "T_SHAPE"), 6, tolerance = 1e-6)
  expect_true(is.finite(manual_num(res, "EWMA_EST_SHAPE")) && manual_num(res, "EWMA_EST_SHAPE") > 0 && manual_num(res, "EWMA_EST_SHAPE") < 1)
  expect_true(manual_num(res, "ERR_BOTH_RC") != 0)

  # Independent R oracle checks (stats::quantile type 2/6, ARIMA, EWMA, ARCH Normal/GED/t)
  df <- load_finex()
  r_aaa <- oracle_finreturns(df$aaa, "simple", mult = 100)[-1]
  q_t2 <- unname(stats::quantile(r_aaa, c(0.05, 0.01), type = 2))
  q_t6 <- unname(stats::quantile(r_aaa, 0.05, type = 6))
  expect_manual_row_approx(e2, "^\\s*AAA\\s+", c(q_t2[1], oracle_var_normal(r_aaa, 5)), tol = 1e-5)
  expect_manual_row_approx(e3, "^\\s*AAA\\s+", c(q_t2[2], oracle_var_normal(r_aaa, 1)), tol = 1e-5)
  expect_manual_row_approx(manual_section(res, "OPT_ALTDEF", "OPT_T"), "^\\s*AAA\\s+", c(q_t6), tol = 1e-4)

  o_ar <- oracle_var_arima(r_aaa, c(2, 0, 0), 5)
  expect_manual_row_approx(e4v, "^\\s*AAA\\s+", c(q_t2[1], oracle_var_normal(r_aaa, 5), o_ar$hist, o_ar$onestep), tol = 5e-3)

  o_ew <- oracle_var_ewma(r_aaa, lambda = 0.95, p = 5)
  expect_manual_row_approx(e5, "^\\s*AAA\\s+", c(q_t2[1], oracle_var_normal(r_aaa, 5), o_ew$hist, o_ew$onestep), tol = 5e-3)
  o_ew_est <- oracle_var_ewma(r_aaa, lambda = NULL, p = 5)
  expect_equal(manual_num(res, "EWMA_EST_SHAPE"), o_ew_est$lambda, tolerance = 5e-3)
  expect_manual_row_approx(
    manual_section(res, "OPT_EWMA_EST"),
    "^\\s*AAA\\s+",
    c(q_t2[1], oracle_var_normal(r_aaa, 5), o_ew_est$hist, o_ew_est$onestep),
    tol = 5e-3
  )

  o_arch_n <- oracle_var_arch(r_aaa, p = 5, dist = "normal")
  expect_manual_output_match(e6a, sprintf("Log likelihood\\s*=\\s*%.1f", round(o_arch_n$ll, 1)))
  expect_manual_row_approx(e6a, "^\\s*_cons\\s+", c(o_arch_n$par[1]), tol = 2e-3)
  expect_manual_row_approx(e6a, "^\\s*L1\\.\\s+", c(o_arch_n$par[2]), tol = 2e-3)
  expect_equal(manual_num(res, "EX6_H1"), o_arch_n$h[1], tolerance = 5e-3)
  expect_equal(manual_num(res, "EX6_HMID"), o_arch_n$h[389], tolerance = 2e-2)
  expect_equal(manual_num(res, "EX6_HLAST"), o_arch_n$h[779], tolerance = 2e-2)
  expect_manual_row_approx(e6v, "^\\s*AAA\\s+", c(q_t2[1], oracle_var_normal(r_aaa, 5), o_arch_n$hist, o_arch_n$onestep), tol = 5e-3)

  o_arch_g <- oracle_var_arch(r_aaa, p = 1, dist = "ged")
  r4_mat <- sapply(c("aaa", "afh", "ard", "cph"), function(nm) oracle_finreturns(df[[nm]], "simple", mult = 100)[-1])
  ged_shapes <- c(
    o_arch_g$shape,
    sapply(c("afh", "ard", "cph"), function(nm) oracle_var_arch(r4_mat[, nm], p = 1, dist = "ged")$shape),
    oracle_var_arch(rowMeans(r4_mat), p = 1, dist = "ged")$shape
  )
  # finvalrisk reports the average GED shape parameter across all 5 series.
  expect_equal(manual_num(res, "EX7_SHAPE"), mean(ged_shapes), tolerance = 0.01)
  expect_manual_row_approx(e7, "^\\s*AAA\\s+", c(q_t2[2], oracle_var_normal(r_aaa, 1), o_arch_g$hist, o_arch_g$onestep), tol = 0.02)

  o_arch_g12 <- oracle_var_arch(r_aaa, p = 1, dist = "ged", shape = 1.2)
  expect_manual_row_approx(e8, "^\\s*AAA\\s+", c(q_t2[2], oracle_var_normal(r_aaa, 1), o_arch_g12$hist, o_arch_g12$onestep), tol = 0.02)

  o_arch_t6 <- oracle_var_arch(r_aaa, p = 1, dist = "t", shape = 6)
  expect_manual_row_approx(
    manual_section(res, "OPT_T", "OPT_EWMA_EST"),
    "^\\s*AAA\\s+",
    c(q_t2[2], oracle_var_normal(r_aaa, 1), o_arch_t6$hist, o_arch_t6$onestep),
    tol = 0.02
  )
})
