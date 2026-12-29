# Stata 19 Financial Statistics Reference Manual — finportfolio
# https://www.stata.com/manuals/finfinportfolio.pdf
#
# Examples 1-8: global min variance, target return, no-short selling, target +
# noshort, max Sharpe (with and without noshort / rfrate), equal weights, fixed
# weights (matrix, varname=#, positional, copy), generate(), sort(), novarlabel,
# error conditions, and independent R oracles.

test_that("finportfolio manual 002: examples 1-8 match Stata manual", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "tsreport",
      "quietly finreturns acme-tks, simple(r_) multiply(100)",
      'display "EX1"',
      "finportfolio minvariance r_aaa-r_ard",
      'display "EX1_N=" %16.12g r(N)',
      'display "EX1_SHORT=" %16.12g r(short)',
      'display "EX1_RET=" %16.12g r(return)',
      'display "EX1_VAR=" %16.12g r(var)',
      'display "EX1_SHARPE=" %16.12g r(sharpe)',
      'display "EX1_METHOD=" r(method)',
      'display "EX2_SUM"',
      "summarize r_aaa-r_ard",
      'display "EX2"',
      "finportfolio minvariance r_aaa-r_ard, target(0.5)",
      'display "EX2_TARGET=" %16.12g r(target)',
      'display "EX3A"',
      "finportfolio minvariance r_aaa-r_cph",
      'display "EX3B"',
      "finportfolio minvariance r_aaa-r_cph, noshort",
      'display "EX3B_SHORT=" %16.12g r(short)',
      'display "EX3B_GAMMA=" %16.12g r(gamma)',
      'display "EX3B_CONV=" %16.12g r(converged)',
      'display "EX4A"',
      "finportfolio minvariance r_aaa-r_cph, target(0.5)",
      'display "EX4B"',
      "finportfolio minvariance r_aaa-r_cph, target(0.5) noshort",
      'display "EX4C"',
      "finportfolio minvariance r_aaa-r_cph, target(0.62) noshort",
      'display "EX4_ERR"',
      "capture finportfolio minvariance r_aaa-r_cph, target(0.67) noshort",
      'display "EX4_RC=" _rc',
      'display "EX5A"',
      "finportfolio maxsharpe r_aaa-r_cph",
      'display "EX5B"',
      "finportfolio maxsharpe r_aaa-r_cph, noshort",
      "generate double rf = fedfunds / 12",
      'display "EX5C"',
      "finportfolio maxsharpe r_aaa-r_cph, rfrate(rf) noshort",
      'display "EX5C_RF=" %16.12g r(rfrate)',
      'display "EX6"',
      "finportfolio equal r_aaa-r_cph",
      'display "EX7A"',
      "matrix w = (0.3, 0.4, 0.2, 0.1)",
      "matrix colnames w = r_aaa r_afh r_ard r_cph",
      "finportfolio fixed r_aaa-r_cph, at(w)",
      'display "EX7B"',
      "finportfolio fixed r_aaa-r_cph, at(r_aaa=0.3 r_afh=0.6 r_cph=0.1)",
      'display "EX7C_POS"',
      "finportfolio fixed r_aaa-r_cph, at(0.1 0.9)",
      'display "EX7D_COPY"',
      "matrix wc = (0.3, 0.4, 0.2, 0.1)",
      "finportfolio fixed r_aaa-r_cph, at(wc, copy)",
      "capture finportfolio fixed r_aaa-r_cph, at(0.5 0.6)",
      'display "EX7_BADSUM_RC=" _rc',
      'display "EX8A"',
      'finportfolio equal r_aaa-r_cph, generate(p_eweight, label("Equal"))',
      'display "EX8A_NEWVAR=" r(newvar)',
      'display "EX8B"',
      'finportfolio minvariance r_aaa-r_cph, noshort generate(p_minvar, label("MinVar"))',
      'display "EX8_SUM"',
      "summarize p_eweight p_minvar",
      'display "SORT_ASC"',
      "finportfolio minvariance r_aaa-r_cph, sort(ascending) novarlabel",
      'display "SORT_DESC"',
      "finportfolio minvariance r_aaa-r_cph, sort(descending) novarlabel",
      'display "SORT_ALPHA"',
      "finportfolio minvariance r_aaa-r_cph, sort(alphabetical) novarlabel",
      'display "QUAD_NS"',
      "finportfolio minvariance r_aaa-r_cph, noshort gamma(1e-10)",
      'display "QUAD_T50"',
      "finportfolio minvariance r_aaa-r_cph, target(0.5) noshort gamma(1e-10)",
      'save "out.dta", replace'
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Example 1
  e1 <- manual_section(res, "EX1", "EX2_SUM")
  expect_manual_output_match(e1, "Global minimum variance portfolio")
  expect_manual_output_match(e1, "Short selling allowed")
  expect_manual_row_approx(e1, "^\\s*AAA\\s+", c(0.0123108), tol = 1e-6)
  expect_manual_row_approx(e1, "^\\s*AFH\\s+", c(0.3763484), tol = 1e-6)
  expect_manual_row_approx(e1, "^\\s*ARD\\s+", c(0.6113408), tol = 1e-6)
  expect_manual_output_match(e1, "Portfolio return\\s+=\\s+0\\.4277")
  expect_manual_output_match(e1, "Portfolio std\\. dev\\.\\s+=\\s+1\\.4432")
  expect_manual_output_match(e1, "Risk-free rate\\s+=\\s+0\\.0000")
  expect_manual_output_match(e1, "Sharpe ratio\\s+=\\s+0\\.2964")
  expect_equal(manual_num(res, "EX1_N"), 779)
  expect_equal(manual_num(res, "EX1_SHORT"), 1)
  expect_equal(manual_tag(res, "EX1_METHOD"), "minvariance")

  # Example 2
  e2 <- manual_section(res, "EX2", "EX3A")
  expect_manual_output_match(e2, "Minimum variance portfolio with fixed return")
  expect_manual_row_approx(e2, "^\\s*AAA\\s+", c(0.1620223), tol = 1e-6)
  expect_manual_row_approx(e2, "^\\s*AFH\\s+", c(0.458066), tol = 1e-6)
  expect_manual_row_approx(e2, "^\\s*ARD\\s+", c(0.3799117), tol = 1e-6)
  expect_manual_output_match(e2, "Portfolio return\\s+=\\s+0\\.5000 \\(fixed return\\)")
  expect_manual_output_match(e2, "Portfolio std\\. dev\\.\\s+=\\s+1\\.5451")
  expect_manual_output_match(e2, "Sharpe ratio\\s+=\\s+0\\.3236")
  expect_equal(manual_num(res, "EX2_TARGET"), 0.5)

  # Example 3
  e3a <- manual_section(res, "EX3A", "EX3B")
  expect_manual_row_approx(e3a, "^\\s*AAA\\s+", c(0.0351662), tol = 1e-6)
  expect_manual_row_approx(e3a, "^\\s*CPH\\s+", c(-0.0479213), tol = 1e-6)
  expect_manual_output_match(e3a, "Portfolio return\\s+=\\s+0\\.4312")
  expect_manual_output_match(e3a, "Portfolio std\\. dev\\.\\s+=\\s+1\\.4419")

  e3b <- manual_section(res, "EX3B", "EX4A")
  expect_manual_output_match(e3b, "Iteration 0:\\s+Penalized variance\\s*=\\s*2\\.61406")
  expect_manual_output_match(e3b, "Short selling not allowed")
  expect_manual_row_approx(e3b, "^\\s*AAA\\s+", c(0.0131033), tol = 1e-5)
  expect_manual_row_approx(e3b, "^\\s*AFH\\s+", c(0.3757663), tol = 1e-5)
  expect_manual_row_approx(e3b, "^\\s*ARD\\s+", c(0.6108308), tol = 1e-5)
  expect_manual_row_approx(e3b, "^\\s*CPH\\s+", c(0.0002995), tol = 1e-5)
  expect_manual_output_match(e3b, "Portfolio return\\s+=\\s+0\\.4278")
  expect_manual_output_match(e3b, "Portfolio std\\. dev\\.\\s+=\\s+1\\.4432")
  expect_equal(manual_num(res, "EX3B_SHORT"), 0)
  expect_equal(manual_num(res, "EX3B_CONV"), 1)

  # Example 4
  e4a <- manual_section(res, "EX4A", "EX4B")
  expect_manual_row_approx(e4a, "^\\s*CPH\\s+", c(-0.1999789), tol = 1e-6)
  expect_manual_output_match(e4a, "Portfolio std\\. dev\\.\\s+=\\s+1\\.5201")

  e4b <- manual_section(res, "EX4B", "EX4C")
  expect_manual_row_approx(e4b, "^\\s*AAA\\s+", c(0.1620458), tol = 1e-5)
  expect_manual_row_approx(e4b, "^\\s*AFH\\s+", c(0.4580245), tol = 1e-5)
  expect_manual_row_approx(e4b, "^\\s*ARD\\s+", c(0.3798646), tol = 1e-5)
  expect_manual_row_approx(e4b, "^\\s*CPH\\s+", c(0.0000651), tol = 1e-5)
  expect_manual_output_match(e4b, "Portfolio std\\. dev\\.\\s+=\\s+1\\.5451")

  e4c <- manual_section(res, "EX4C", "EX4_ERR")
  expect_manual_row_approx(e4c, "^\\s*AAA\\s+", c(0.3933788), tol = 1e-4)
  expect_manual_row_approx(e4c, "^\\s*AFH\\s+", c(0.6063672), tol = 1e-4)
  expect_manual_output_match(e4c, "Portfolio std\\. dev\\.\\s+=\\s+2\\.0589")
  expect_manual_output_match(e4c, "Sharpe ratio\\s+=\\s+0\\.3011")
  expect_true(manual_num(res, "EX4_RC") != 0)

  # Example 5
  e5a <- manual_section(res, "EX5A", "EX5B")
  expect_manual_row_approx(e5a, "^\\s*AAA\\s+", c(0.3103278), tol = 1e-6)
  expect_manual_row_approx(e5a, "^\\s*CPH\\s+", c(-0.2657363), tol = 1e-6)
  expect_manual_output_match(e5a, "Portfolio return\\s+=\\s+0\\.5297")
  expect_manual_output_match(e5a, "Portfolio std\\. dev\\.\\s+=\\s+1\\.5982")
  expect_manual_output_match(e5a, "Sharpe ratio\\s+=\\s+0\\.3315")

  e5b <- manual_section(res, "EX5B", "EX5C")
  expect_manual_row_approx(e5b, "^\\s*AAA\\s+", c(0.1855063), tol = 1e-5)
  expect_manual_row_approx(e5b, "^\\s*AFH\\s+", c(0.4702679), tol = 1e-5)
  expect_manual_row_approx(e5b, "^\\s*ARD\\s+", c(0.3433929), tol = 1e-5)
  expect_manual_row_approx(e5b, "^\\s*CPH\\s+", c(0.0008328), tol = 1e-5)
  expect_manual_output_match(e5b, "Portfolio return\\s+=\\s+0\\.5112")
  expect_manual_output_match(e5b, "Sharpe ratio\\s+=\\s+0\\.3240")

  e5c <- manual_section(res, "EX5C", "EX6")
  expect_manual_row_approx(e5c, "^\\s*AAA\\s+", c(0.1393517), tol = 1e-5)
  expect_manual_row_approx(e5c, "^\\s*AFH\\s+", c(0.8603745), tol = 1e-5)
  expect_manual_output_match(e5c, "Portfolio return\\s+=\\s+0\\.6459")
  expect_manual_output_match(e5c, "Portfolio std\\. dev\\.\\s+=\\s+2\\.2554")
  expect_manual_output_match(e5c, "Risk-free rate\\s+=\\s+0\\.4002 \\(rf\\)")
  expect_manual_output_match(e5c, "Sharpe ratio\\s+=\\s+0\\.1082")

  # Example 6 & 7
  e6 <- manual_section(res, "EX6", "EX7A")
  expect_manual_output_match(e6, "Portfolio return\\s+=\\s+0\\.4809")
  expect_manual_output_match(e6, "Portfolio std\\. dev\\.\\s+=\\s+1\\.6167")
  expect_manual_output_match(e6, "Sharpe ratio\\s+=\\s+0\\.2975")

  e7a <- manual_section(res, "EX7A", "EX7B")
  expect_manual_output_match(e7a, "Portfolio return\\s+=\\s+0\\.5303")
  expect_manual_output_match(e7a, "Portfolio std\\. dev\\.\\s+=\\s+1\\.6861")
  expect_manual_output_match(e7a, "Sharpe ratio\\s+=\\s+0\\.3145")

  e7b <- manual_section(res, "EX7B", "EX7C_POS")
  expect_manual_row_approx(e7b, "^\\s*ARD\\s+", c(0), tol = 1e-8)
  expect_manual_output_match(e7b, "Portfolio return\\s+=\\s+0\\.6059")
  expect_manual_output_match(e7b, "Portfolio std\\. dev\\.\\s+=\\s+2\\.0311")
  expect_manual_output_match(e7b, "Sharpe ratio\\s+=\\s+0\\.2983")
  expect_true(manual_num(res, "EX7_BADSUM_RC") != 0)

  # Example 8
  expect_equal(manual_tag(res, "EX8A_NEWVAR"), "p_eweight")
  e8s <- manual_section(res, "EX8_SUM", "SORT_ASC")
  expect_manual_row_approx(e8s, "^\\s*p_eweight\\s+", c(779, 0.4809442, 1.616726, -9.104359, 6.934312), tol = 1e-4)
  expect_manual_row_approx(e8s, "^\\s*p_minvar\\s+", c(779, 0.4277795, 1.443208, -6.640849, 6.721109), tol = 1e-4)

  # Sorting check
  sasc <- manual_section(res, "SORT_ASC", "SORT_DESC")
  expect_true(grep("r_cph", sasc$lines)[1] < grep("r_aaa", sasc$lines)[1])
  sdesc <- manual_section(res, "SORT_DESC", "SORT_ALPHA")
  expect_true(grep("r_ard", sdesc$lines)[1] < grep("r_cph", sdesc$lines)[1])

  # Independent R oracle verification of generated portfolio series, quadprog QP, minvar & maxsharpe
  df <- load_finex()
  R3 <- sapply(c("aaa", "afh", "ard"), function(nm) oracle_finreturns(df[[nm]], "simple", mult = 100)[-1])
  R4 <- sapply(c("aaa", "afh", "ard", "cph"), function(nm) oracle_finreturns(df[[nm]], "simple", mult = 100)[-1])
  rf_sim <- (as.numeric(df$fedfunds) / 12)[-1]
  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  o_eq <- oracle_finportfolio_equal(R4)
  o_mv <- oracle_finportfolio_minvar(R4, noshort = TRUE)
  expect_equal(as.numeric(out$p_eweight[-1]), drop(R4 %*% o_eq$w), tolerance = 1e-10)
  expect_equal(as.numeric(out$p_minvar[-1]), drop(R4 %*% o_mv$w), tolerance = 1e-4)

  # quadprog::solve.QP oracles: unconstrained Ex 2, Ex 3a, Ex 4a
  S3 <- stats::cov(R3); mu3 <- colMeans(R3)
  qp_e2 <- quadprog::solve.QP(2 * S3, rep(0, 3), cbind(rep(1, 3), mu3), c(1, 0.5), meq = 2)$solution
  for (j in seq_along(c("AAA", "AFH", "ARD"))) {
    expect_manual_row_approx(e2, paste0("^\\s*", c("AAA", "AFH", "ARD")[j], "\\s+"), c(qp_e2[j]), tol = 1e-6)
  }
  S4 <- stats::cov(R4); mu4 <- colMeans(R4)
  lbls4 <- c("AAA", "AFH", "ARD", "CPH")
  qp_e3a <- quadprog::solve.QP(2 * S4, rep(0, 4), matrix(1, 4, 1), 1, meq = 1)$solution
  qp_e4a <- quadprog::solve.QP(2 * S4, rep(0, 4), cbind(rep(1, 4), mu4), c(1, 0.5), meq = 2)$solution
  for (j in seq_along(lbls4)) {
    expect_manual_row_approx(e3a, paste0("^\\s*", lbls4[j], "\\s+"), c(qp_e3a[j]), tol = 1e-6)
    expect_manual_row_approx(e4a, paste0("^\\s*", lbls4[j], "\\s+"), c(qp_e4a[j]), tol = 1e-6)
  }

  # quadprog::solve.QP oracles: noshort in the gamma -> 0 limit
  qp_ns <- quadprog::solve.QP(2 * S4, rep(0, 4), cbind(rep(1, 4), diag(4)), c(1, rep(0, 4)), meq = 1)$solution
  qp_t50 <- quadprog::solve.QP(2 * S4, rep(0, 4), cbind(rep(1, 4), mu4, diag(4)), c(1, 0.5, rep(0, 4)), meq = 2)$solution
  q_ns_sec <- manual_section(res, "QUAD_NS", "QUAD_T50")
  q_t50_sec <- manual_section(res, "QUAD_T50")
  for (j in seq_along(lbls4)) {
    expect_manual_row_approx(q_ns_sec, paste0("^\\s*", lbls4[j], "\\s+"), c(qp_ns[j]), tol = 1e-4)
    expect_manual_row_approx(q_t50_sec, paste0("^\\s*", lbls4[j], "\\s+"), c(qp_t50[j]), tol = 1e-4)
  }

  # oracle_finportfolio_minvar for penalized target noshort Ex 4b and Ex 4c
  o_4b <- oracle_finportfolio_minvar(R4, target = 0.5, noshort = TRUE)
  o_4c <- oracle_finportfolio_minvar(R4, target = 0.62, noshort = TRUE)
  for (j in seq_along(lbls4)) {
    expect_manual_row_approx(e4b, paste0("^\\s*", lbls4[j], "\\s+"), c(o_4b$w[j]), tol = 1e-4)
    expect_manual_row_approx(e4c, paste0("^\\s*", lbls4[j], "\\s+"), c(o_4c$w[j]), tol = 1e-4)
  }

  # oracle_finportfolio_maxsharpe for Ex 5a, Ex 5b, Ex 5c
  o_5a <- oracle_finportfolio_maxsharpe(R4, noshort = FALSE)
  o_5b <- oracle_finportfolio_maxsharpe(R4, noshort = TRUE)
  o_5c <- oracle_finportfolio_maxsharpe(R4, noshort = TRUE, rf = rf_sim)
  for (j in seq_along(lbls4)) {
    expect_manual_row_approx(e5a, paste0("^\\s*", lbls4[j], "\\s+"), c(o_5a$w[j]), tol = 1e-6)
    expect_manual_row_approx(e5b, paste0("^\\s*", lbls4[j], "\\s+"), c(o_5b$w[j]), tol = 1e-4)
    expect_manual_row_approx(e5c, paste0("^\\s*", lbls4[j], "\\s+"), c(o_5c$w[j]), tol = 1e-4)
  }
  expect_manual_output_match(e5c, sprintf("Portfolio return\\s+=\\s+%.4f", round(o_5c$ret, 4)))
  expect_manual_output_match(e5c, sprintf("Portfolio std\\. dev\\.\\s+=\\s+%.4f", round(o_5c$sd, 4)))
  expect_manual_output_match(e5c, sprintf("Sharpe ratio\\s+=\\s+%.4f", round(o_5c$sharpe, 4)))
})
