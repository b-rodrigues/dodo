# Stata 19 Financial Statistics Reference Manual — finsummarize
# https://www.stata.com/manuals/finfinsummarize.pdf
#
# Examples 1-4: basic summary, risk-free rate and benchmark(..., adjust),
# statistics(), detail (joint GMM SEs/z/p/CIs), plus post (test/lincom/nlcom),
# nodfk, vce(hac nwest 4), novarlabel, coeflegend, and R GMM oracle checks.

test_that("finsummarize manual 008: examples 1-4 match Stata manual and R GMM oracle", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns acme-tks, simple(r_) multiply(100)",
      'display "EX1"',
      "finsummarize r_acme-r_tyr",
      'display "EX1_N=" %16.12g r(N)',
      'display "EX1_ADJ=" %16.12g r(adjust)',
      "generate double rf = fedfunds / 12",
      "quietly finreturns sp500, simple(rmkt) multiply(100)",
      'display "EX2"',
      "finsummarize r_acme-r_tyr, rfrate(rf) benchmark(rmkt, adjust)",
      'display "EX2_ADJ=" %16.12g r(adjust)',
      'display "EX2_RF=" r(rfrate)',
      'display "EX2_BM=" r(benchmark)',
      'display "EX3"',
      "finsummarize r_acme-r_tyr, rfrate(rf) benchmark(rmkt, adjust) statistics(sharpe jensen)",
      'display "EX4"',
      "finsummarize r_bat r_iron, rfrate(rf) benchmark(rmkt, adjust) detail",
      dodo_mat_display_lines("r(b)", "EX4_B", 1, 12),
      dodo_mat_display_lines("r(V)", "EX4_V", 12, 12),
      'display "POST_SEC"',
      "finsummarize r_bat r_iron, rfrate(rf) benchmark(rmkt, adjust) detail post",
      "test [r_bat]sharpe = [r_iron]sharpe",
      'display "POST_CHI2=" %16.12g r(chi2)',
      'display "NODFK_SEC"',
      "finsummarize r_bat, rfrate(rf) benchmark(rmkt, adjust) detail nodfk",
      dodo_mat_display_lines("r(b)", "NODFK_B", 1, 6),
      'display "NOVAR_SEC"',
      "finsummarize r_acme, novarlabel",
      'display "COEFLEG_SEC"',
      "finsummarize r_bat, detail coeflegend"
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Financial summary statistics")
  expect_manual_output_match(e1, "Number of obs\\s*=\\s*779")
  expect_manual_output_match(e1, "Sample:\\s+1955m2 thru 2019m12")
  expect_manual_row_approx(e1, "^\\s*ACME\\s+", c(0.4517, 1.1856, 0.3810), tol = 1e-4)
  expect_manual_row_approx(e1, "^\\s*BAT\\s+", c(0.9052, 5.4073, 0.1674), tol = 1e-4)
  expect_manual_row_approx(e1, "^\\s*IRON\\s+", c(1.0214, 6.5625, 0.1556), tol = 1e-4)
  expect_manual_row_approx(e1, "^\\s*DUNE\\s+", c(1.0593, 6.6088, 0.1603), tol = 1e-4)
  expect_manual_row_approx(e1, "^\\s*TYR\\s+", c(0.7028, 3.9642, 0.1773), tol = 1e-4)
  expect_equal(manual_num(res, "EX1_N"), 779)
  expect_equal(manual_num(res, "EX1_ADJ"), 0)

  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_row_approx(e2, "^\\s*ACME\\s+", c(0.4517, 1.1856, 0.0443, 0.3816, 0.0192, 0.1340), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*BAT\\s+", c(0.9052, 5.4073, 0.0927, 0.3316, 0.1421, 1.5217), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*IRON\\s+", c(1.0214, 6.5625, 0.0941, 0.3351, 0.1794, 1.8526), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*DUNE\\s+", c(1.0593, 6.6088, 0.0991, 0.3534, 0.2147, 1.8640), tol = 1e-4)
  expect_manual_row_approx(e2, "^\\s*TYR\\s+", c(0.7028, 3.9642, 0.0756, 0.2780, 0.0433, 1.0870), tol = 1e-4)
  expect_manual_output_match(e2, "Notes: Variables adjusted for risk-free rate rf\\.")
  expect_equal(manual_num(res, "EX2_ADJ"), 1)
  expect_equal(manual_tag(res, "EX2_RF"), "rf")
  expect_equal(manual_tag(res, "EX2_BM"), "rmkt")

  e3 <- manual_section(res, "EX3", "EX4")
  expect_manual_row_approx(e3, "^\\s*ACME\\s+", c(0.4517, 1.1856, 0.0443, 0.0192), tol = 1e-4)
  expect_manual_row_approx(e3, "^\\s*DUNE\\s+", c(1.0593, 6.6088, 0.0991, 0.2147), tol = 1e-4)

  e4 <- manual_section(res, "EX4", "POST_SEC")
  expect_manual_row_approx(e4, "^\\s*mean\\s+", c(0.9051807, 0.1936109, 4.68, 0.000, 0.5257104, 1.284651), tol = 1e-4, label = "bat mean")
  expect_manual_row_approx(e4, "^\\s*sd\\s+", c(5.407262, 0.1974776, 27.38, 0.000, 5.020213, 5.794311), tol = 1e-4, label = "bat sd")
  expect_manual_row_approx(e4, "^\\s*sharpe\\s+", c(0.0927026, 0.0369553, 2.51, 0.012, 0.0202714, 0.1651337), tol = 1e-4, label = "bat sharpe")
  expect_manual_row_approx(e4, "^\\s*treynor\\s+", c(0.3316203, 0.1276876, 2.60, 0.009, 0.0813572, 0.5818835), tol = 1e-4, label = "bat treynor")
  expect_manual_row_approx(e4, "^\\s*alpha\\s+", c(0.1421061, 0.0420959, 3.38, 0.001, 0.0595997, 0.2246125), tol = 1e-4, label = "bat alpha")
  expect_manual_row_approx(e4, "^\\s*beta\\s+", c(1.521697, 0.0124204, 122.52, 0.000, 1.497353, 1.54604), tol = 1e-4, label = "bat beta")
  expect_manual_row_approx(e4, "^\\s*mean\\s+", c(1.021351, 0.2349746, 4.35, 0.000, 0.5608094, 1.481893), tol = 1e-4, label = "iron mean")
  expect_manual_row_approx(e4, "^\\s*beta\\s+", c(1.852581, 0.0149286, 124.10, 0.000, 1.823322, 1.881841), tol = 1e-4, label = "iron beta")

  # Independent R GMM oracle verification (Examples 1, 2, 4, nodfk, and Wald test)
  df <- load_finex()
  rf <- (df$fedfunds / 12)[-1]
  rmkt <- oracle_finreturns(df$sp500, "simple", mult = 100)[-1]
  R5 <- sapply(c("acme", "bat", "iron", "dune", "tyr"), function(nm) oracle_finreturns(df[[nm]], "simple", mult = 100)[-1])
  o1 <- oracle_finsummarize(R5)
  o2 <- oracle_finsummarize(R5, rf = rf, bench = rmkt, adjust = TRUE)
  lbls5 <- c("ACME", "BAT", "IRON", "DUNE", "TYR")
  for (j in seq_along(lbls5)) {
    pat <- paste0("^\\s*", lbls5[j], "\\s+")
    expect_manual_row_approx(e1, pat, unname(o1$est_mat[j, ]), tol = 1e-4)
    expect_manual_row_approx(e2, pat, unname(o2$est_mat[j, ]), tol = 1e-4)
  }

  R2 <- R5[, c("bat", "iron")]
  o <- oracle_finsummarize(R2, rf = rf, bench = rmkt, adjust = TRUE)
  expect_equal(drop(read_dodo_mat_tags(res, "EX4_B", 1, 12)), as.numeric(o$b), tolerance = 1e-7)
  expect_equal(read_dodo_mat_tags(res, "EX4_V", 12, 12), unname(o$V), tolerance = 1e-6)

  o_nodfk <- oracle_finsummarize(R2[, 1, drop = FALSE], rf = rf, bench = rmkt, adjust = TRUE, nodfk = TRUE)
  expect_equal(drop(read_dodo_mat_tags(res, "NODFK_B", 1, 6)), as.numeric(o_nodfk$b), tolerance = 1e-7)

  # test [r_bat]sharpe = [r_iron]sharpe exact GMM Wald chi2
  wald_sh <- unname(((o$b[3] - o$b[9])^2) / (o$V[3, 3] + o$V[9, 9] - 2 * o$V[3, 9]))
  expect_equal(manual_num(res, "POST_CHI2"), wald_sh, tolerance = 1e-5)
  expect_manual_output_match(manual_section(res, "NOVAR_SEC", "COEFLEG_SEC"), "r_acme")
  expect_manual_output_match(manual_section(res, "COEFLEG_SEC"), "_b\\[")
})
