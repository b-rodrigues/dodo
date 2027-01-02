test_that("PSS negative-effect one-sided tests match R analytical values", {
  res <- run_pss(c(
    "power onemean 10 8, sd(4) onesided",
    'display "OM_N=" r(N)',
    "power onemean 10 8, sd(4) n(27) onesided",
    'display "OM_P=" r(power)',
    "power cox, n(100) onesided",
    'display "COX_P=" r(power)'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "OM_N", 27, tol = 1e-6)
  p_r <- power.t.test(n = 27, delta = 2, sd = 4, sig.level = 0.05,
                      type = "one.sample", alternative = "one.sided")$power
  expect_pss_scalar(res, "OM_P", p_r, tol = 1e-4)
  cox_p <- as.numeric(sub("^\\s*COX_P=\\s*", "", grep("^\\s*COX_P=", res$lines, value = TRUE)[1]))
  expect_true(cox_p > 0.8)
})

test_that("PSS r(pss_table), error codes, stale matrix clearing, and table options work", {
  res <- run_pss(c(
    "power onemean 0 1, sd(2)",
    "matrix T = r(pss_table)",
    'display "TBL_ROWS=" rowsof(T)',
    "capture noisily power logrank, hratio(0.5) simpson(0.5 0.7)",
    'display "LR_RC=" _rc',
    "capture noisily ciwidth onemean, width(1) level(95) alpha(0.05)",
    'display "CW_RC=" _rc',
    "capture noisily power onemean 0 1, sdd(2)",
    'display "UNK_RC=" _rc',
    "capture noisily power onemean 0 1, power(0.8) beta(0.2)",
    'display "PB_RC=" _rc'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "TBL_ROWS", 1, tol = 1e-6)
  expect_pss_scalar(res, "LR_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "CW_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "UNK_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "PB_RC", 198, tol = 1e-6)
})

test_that("PSS table() custom labels/formats/divider/noheader and graph implies notable", {
  res <- run_pss(c(
    'power onemean 0 1, sd(2) n(20 30) table(N power, labels(N "Sample") formats(power "%6.3f") divider)'
  ))
  expect_pss_ok(res)
  expect_pss_output(res, "Sample")
  expect_pss_output(res, "\\|")

  res_g <- run_pss(c("power onemean 0 1, sd(2) graph"))
  expect_pss_ok(res_g)
  graph_notes <- grep("power graph rendered", res_g$lines)
  expect_equal(length(graph_notes), 1L)
  expect_false(any(grepl("Study parameters:", res_g$lines)))
})

test_that("ciwidth multi-value level() produces 3 rows and ASCII Student's t", {
  res <- run_pss(c(
    "ciwidth onemean, width(1) level(90 95 99)",
    "matrix T = r(pss_table)",
    'display "CW_ROWS=" rowsof(T)'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "CW_ROWS", 3, tol = 1e-6)
  expect_pss_output(res, "Student's t")
})

test_that("Fisher exact two-sided power matches exact R calculation", {
  n1 <- 10L
  n2 <- 12L
  p1 <- 0.2
  p2 <- 0.6
  exact_power <- 0
  for (k1 in 0:n1) {
    pk1 <- dbinom(k1, n1, p1)
    for (k2 in 0:n2) {
      m <- matrix(c(k1, n1 - k1, k2, n2 - k2), nrow = 2)
      if (fisher.test(m, alternative = "two.sided")$p.value <= 0.05) {
        exact_power <- exact_power + pk1 * dbinom(k2, n2, p2)
      }
    }
  }
  res <- run_pss(c(
    "power twoproportions 0.2 0.6, n1(10) n2(12) test(fisher)",
    'display "FISH_P=" r(power)'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "FISH_P", exact_power, tol = 1e-6)
})

test_that("Previously single-row methods expand multi-scenario tables", {
  res <- run_pss(c(
    "power repeated 1 1.2 1.4, n(30 40)",
    "matrix T = r(pss_table)",
    'display "REP_ROWS=" rowsof(T)',
    "power trend 0.1 0.2 0.3, n(60 90)",
    "matrix T = r(pss_table)",
    'display "TRD_ROWS=" rowsof(T)',
    "power cmh 0.2 0.3, oratio(2) n(100 200)",
    "matrix T = r(pss_table)",
    'display "CMH_ROWS=" rowsof(T)',
    "power exponential 0.1 0.2, n(100 200)",
    "matrix T = r(pss_table)",
    'display "EXP_ROWS=" rowsof(T)',
    "power logrank, hratio(0.5 0.7) n(100)",
    "matrix T = r(pss_table)",
    'display "LR_ROWS=" rowsof(T)',
    "power twomeans 0 1, m1(10) k1(5 10) cluster",
    "matrix T = r(pss_table)",
    'display "TMC_ROWS=" rowsof(T)',
    "power twoproportions 0.2 0.4, m1(10) k1(5 10) cluster",
    "matrix T = r(pss_table)",
    'display "TPC_ROWS=" rowsof(T)',
    "power logistic, x(distribution(bernoulli 0.5) oratio(1.5 2.0)) intercept(-1)",
    "matrix T = r(pss_table)",
    'display "LOG_ROWS=" rowsof(T)'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "REP_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "TRD_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "CMH_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "EXP_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "LR_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "TMC_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "TPC_ROWS", 2, tol = 1e-6)
  expect_pss_scalar(res, "LOG_ROWS", 2, tol = 1e-6)
})

test_that("Unbalanced twomeans reports Actual sample sizes and omits N per group", {
  res1 <- run_pss(c("power twomeans 0 1, n(101) sd(2)"))
  expect_pss_ok(res1)
  expect_pss_output(res1, "Actual sample sizes:")

  res2 <- run_pss(c("power twomeans 0 1, n(99) nratio(2) sd(2)"))
  expect_pss_ok(res2)
  expect_pss_output(res2, "\\bN1\\b")
  expect_pss_output(res2, "\\bN2\\b")
  expect_false(any(grepl("N per group", res2$lines, fixed = TRUE)))
})

test_that("expect_pss_scalar escapes regex metacharacters like C*m", {
  res <- run_pss(c("power oneway 1 2 4, contrast(-1 0 1)"))
  expect_pss_ok(res)
  expect_pss_scalar(res, "C*m", 3, tol = 1e-6)
})

test_that("power and ciwidth clear stale r() matrices", {
  res <- run_pss(c(
    "clear",
    "set obs 10",
    "gen x = _n",
    "gen y = 2 * _n + 1",
    "correlate x y",
    "capture matrix list r(C)",
    'display "CORR_RC=" _rc',
    "power onemean 0 1, sd(2)",
    "capture matrix list r(C)",
    'display "AFTER_PWR_RC=" _rc',
    "correlate x y",
    "ciwidth onemean, width(1)",
    "capture matrix list r(C)",
    'display "AFTER_CW_RC=" _rc'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "CORR_RC", 0, tol = 1e-6)
  after_pwr <- as.numeric(sub("^\\s*AFTER_PWR_RC=\\s*", "", grep("^\\s*AFTER_PWR_RC=", res$lines, value = TRUE)[1]))
  after_cw <- as.numeric(sub("^\\s*AFTER_CW_RC=\\s*", "", grep("^\\s*AFTER_CW_RC=", res$lines, value = TRUE)[1]))
  expect_true(after_pwr != 0)
  expect_true(after_cw != 0)
})

test_that("Second-pass PSS fixes: r(direction), ciwidth abbrevs, logistic, survival, oneway, iterate", {
  res <- run_pss(c(
    "power onemean 10 8, sd(4) onesided",
    'display "DIR=" r(direction)',
    "ciwidth twomeans, width(1) knownsd",
    "ciwidth onemean, width(1) alp(0.1)",
    'display "CW_LVL=" r(level)',
    "capture noisily power cox 0",
    'display "COX0_RC=" _rc',
    "capture noisily power exponential 0.5 0.5",
    'display "EXP0_RC=" _rc',
    "capture noisily power logrank, hratio(1)",
    'display "LR1_RC=" _rc',
    "capture noisily power logrank, hratio(0.5) onesided direction(upper)",
    'display "LRD_RC=" _rc',
    "capture noisily power twomeans 0 1, m1(20) k2(10) cluster",
    'display "CL_RC=" _rc',
    "capture noisily power onemean 0 1, sd(2) iterate(2)",
    'display "IT_RC=" _rc',
    "power oneway 1 2 3 4 5 6, n1(10) n2(10) n3(10) n4(10) n5(10) n6(10)",
    'display "OW6_N=" r(N)'
  ))
  expect_pss_ok(res)
  expect_pss_output(res, "DIR=lower")
  expect_pss_output(res, "Normal two-sided CI")
  expect_pss_scalar(res, "CW_LVL", 90, tol = 1e-6)
  expect_pss_scalar(res, "COX0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "EXP0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "LR1_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "LRD_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "CL_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "IT_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "OW6_N", 60, tol = 1e-6)
})

test_that("Third-pass defensive edge cases: 0-groups, discrete nulls, survival n1/n2, study N1", {
  res <- run_pss(c(
    "capture noisily power oneway, varmeans(0.5)",
    'display "OW0_RC=" _rc',
    "capture noisily power oneway, ngroups(0) varmeans(0.5)",
    'display "OWG0_RC=" _rc',
    "power oneway, varmeans(0.5) n1(10) n2(10) n3(10)",
    'display "OW_INF_N=" r(N)',
    "capture noisily power twoway, nrows(0) ncols(2) varrow(1)",
    'display "TW0_RC=" _rc',
    "capture noisily power oneproportion 0.5 0.5, test(binomial)",
    'display "OPB0_RC=" _rc',
    "capture noisily power oneproportion 0.5 0.3, test(binomial) onesided direction(upper)",
    'display "OPBD_RC=" _rc',
    "capture noisily power twoproportions 0.5 0.5, test(fisher)",
    'display "TPF0_RC=" _rc',
    "capture noisily power twoproportions 0.6 0.4, test(fisher) onesided direction(upper)",
    'display "TPFD_RC=" _rc',
    "capture noisily power onemean 10 10, m(10) cluster",
    'display "OMC0_RC=" _rc',
    "power exponential 0.1 0.2, n1(50) n2(50)",
    'display "EXPN12_P=" r(power)',
    "power logrank, hratio(0.5) n1(50) n2(50)",
    'display "LRN12_P=" r(power)',
    "power twomeans 0 1, n1(10) nratio(1.37) sd(2)"
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "OW0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "OWG0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "OW_INF_N", 30, tol = 1e-6)
  expect_pss_scalar(res, "TW0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "OPB0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "OPBD_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "TPF0_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "TPFD_RC", 198, tol = 1e-6)
  expect_pss_scalar(res, "OMC0_RC", 198, tol = 1e-6)
  expect_pss_output(res, "N2/N1\\s*=\\s*1\\.37")
  expect_false(any(grepl("^\\s*N\\s*=\\s*24\\b", res$lines)))
})

test_that("Final audit: uppercase matrix names, exponential ES round-trip, direction, ciwidth r(power)", {
  res <- run_pss(c(
    "matrix S = (1, 0.5, 0.25 \\ 0.5, 1, 0.5 \\ 0.25, 0.5, 1)",
    "power repeated 1 1.2 1.4, covmatrix(S) factor(within) n(25)",
    "matrix M = (1, 2, 3)",
    "power oneway M",
    "power exponential 0.2, n(100) power(0.8) aperiod(2) fperiod(3)",
    'display "EXP_H2=" r(h2)',
    "local h2 = r(h2)",
    "power exponential 0.2 `h2', n(100) aperiod(2) fperiod(3)",
    'display "EXP_RT_P=" r(power)',
    "capture noisily power twocorrelations 0.5 0.6, n1(10) compute(n2) onesided",
    'display "TC_INF_RC=" _rc',
    "power onevariance 2 1, onesided",
    'display "OV_DIR=" r(direction)',
    "ciwidth onemean, width(1)",
    "capture confirm scalar r(power)",
    'display "CW_PWR_RC=" _rc',
    "power pairedproportions 0.1, diff(0.1 0.2) prdiscordant(0.5)",
    "matrix T = r(pss_table)",
    'display "PP_ROWS=" rowsof(T)'
  ))
  expect_pss_ok(res)
  expect_pss_scalar(res, "EXP_RT_P", 0.8, tol = 1e-5)
  expect_pss_scalar(res, "TC_INF_RC", 198, tol = 1e-6)
  expect_pss_output(res, "OV_DIR=lower")
  cw_rc <- as.numeric(sub("^\\s*CW_PWR_RC=\\s*", "", grep("^\\s*CW_PWR_RC=", res$lines, value = TRUE)[1]))
  expect_true(cw_rc != 0)
  expect_pss_scalar(res, "PP_ROWS", 2, tol = 1e-6)
})
