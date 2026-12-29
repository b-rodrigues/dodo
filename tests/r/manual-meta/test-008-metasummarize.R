# Stata 19 Meta-Analysis Reference Manual — meta summarize
# https://www.stata.com/manuals/metametasummarize.pdf
#
# Examples 1-13: REML, DL, fixed, common, Knapp-Hartung, prediction interval,
# sensitivity (tau2/i2), level/tdistribution/eform/sort, subgroup (1 & 2 vars),
# correlations (fisherz & correlation/tanh), single proportion (invftukey,
# ivariance, citype(wilson)), cumulative (incl. by/descending), leave-one-out.

test_that("meta summarize examples 1-4: REML, DL, fixed, common", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "keep in 1/10",
      'display "EX1"',
      "meta summarize",
      'display "EX2"',
      "meta summarize, random(dlaird) nometashow",
      "quietly meta update, nometashow",
      'display "EX3"',
      "meta summarize, fixed",
      'display "EX4"',
      "meta summarize, common"
    ),
    data = "pupiliqset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1", "EX2")
  expect_manual_output_match(e1, "Number of studies\\s+=\\s+10")
  expect_manual_output_match(e1, "Method:\\s+REML")
  expect_manual_output_match(e1, "tau2\\s+=\\s+0\\.0754")
  expect_manual_output_match(e1, "I2 \\(%\\)\\s+=\\s+74\\.98")
  expect_manual_output_match(e1, "H2\\s+=\\s+4\\.00")
  expect_manual_row_approx(e1, "Rosenthal et al\\., 1974", c(0.030, -0.215, 0.275, 12.39), tol = 1e-2)
  expect_manual_row_approx(e1, "Maxwell, 1970", c(0.800, 0.308, 1.292, 8.15), tol = 1e-2)
  expect_manual_row_approx(e1, "^\\s*theta\\s+", c(0.134, -0.075, 0.342), tol = 2e-3)
  expect_manual_output_match(e1, "Test of theta = 0:\\s+z =\\s+1\\.26\\s+Prob > \\|z\\| =\\s+0\\.2085")
  expect_manual_output_match(e1, "Test of homogeneity:\\s+Q = chi2\\(9\\) =\\s+26\\.21\\s+Prob > Q =\\s+0\\.0019")

  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_output_match(e2, "Method:\\s+DerSimonian-Laird")
  expect_manual_output_match(e2, "tau2\\s+=\\s+0\\.0481")
  expect_manual_output_match(e2, "I2 \\(%\\)\\s+=\\s+65\\.66")
  expect_manual_output_match(e2, "H2\\s+=\\s+2\\.91")
  expect_manual_row_approx(e2, "^\\s*theta\\s+", c(0.117, -0.061, 0.296), tol = 2e-3)
  expect_manual_output_match(e2, "Test of theta = 0:\\s+z =\\s+1\\.29\\s+Prob > \\|z\\| =\\s+0\\.1967")

  e3 <- manual_section(res, "EX3", "EX4")
  expect_manual_output_match(e3, "Fixed-effects model")
  expect_manual_output_match(e3, "I2 \\(%\\)\\s+=\\s+65\\.66")
  expect_manual_row_approx(e3, "^\\s*theta\\s+", c(0.051, -0.045, 0.146), tol = 2e-3)
  expect_manual_output_match(e3, "Test of theta = 0:\\s+z =\\s+1\\.04\\s+Prob > \\|z\\| =\\s+0\\.2974")

  e4 <- manual_section(res, "EX4")
  expect_manual_output_match(e4, "Common-effect model")
  expect_false(any(grepl("Test of homogeneity:", e4$lines)))
  expect_manual_row_approx(e4, "^\\s*theta\\s+", c(0.051, -0.045, 0.146), tol = 2e-3)
})

test_that("meta summarize examples 5-8: KH, predinterval, sensitivity, level/tdist/eform/sort", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "keep in 1/10",
      "quietly meta update, nometashow",
      'display "EX5A"',
      "meta summarize, se(khartung) nostudies",
      'display "EX5B"',
      "meta summarize, se(khartung, truncated) nostudies",
      'display "EX6"',
      "meta summarize, predinterval(90) nostudies",
      'display "EX7A"',
      "meta summarize, tau2(0.25) nostudies",
      'display "EX7B"',
      "meta summarize, i2(10) nostudies",
      'display "EX8A"',
      "meta summarize, level(90) tdistribution",
      'display "EX8B"',
      "meta summarize, eform sort(_meta_weight, descending)"
    ),
    data = "pupiliqset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e5a <- manual_section(res, "EX5A", "EX5B")
  expect_manual_output_match(e5a, "SE adjustment:\\s+Knapp-Hartung")
  expect_manual_row_approx(e5a, "^\\s*theta\\s+", c(0.1335309, 0.1215065, 1.10, 0.300, -0.1413358, 0.4083976), tol = 1e-3)

  e6 <- manual_section(res, "EX6", "EX7A")
  expect_manual_row_approx(e6, "^\\s*theta\\s+", c(0.1335309, 0.1061617, 1.26, 0.208, -0.0745422, 0.3416041), tol = 1e-3)
  expect_manual_output_match(e6, "90% prediction interval for theta:\\s+\\[-0\\.414,\\s*0\\.681\\]")

  e7a <- manual_section(res, "EX7A", "EX7B")
  expect_manual_output_match(e7a, "tau2\\s+=\\s+0\\.2500")
  expect_manual_output_match(e7a, "I2 \\(%\\)\\s+=\\s+90\\.86")
  expect_manual_output_match(e7a, "H2\\s+=\\s+10\\.94")
  expect_manual_row_approx(e7a, "^\\s*theta\\s+", c(0.173588, 0.171407, 1.01, 0.311, -0.1623636, 0.5095395), tol = 1e-4)

  e7b <- manual_section(res, "EX7B", "EX8A")
  expect_manual_output_match(e7b, "tau2\\s+=\\s+0\\.0028")
  expect_manual_output_match(e7b, "I2 \\(%\\)\\s+=\\s+10\\.00")
  expect_manual_output_match(e7b, "H2\\s+=\\s+1\\.11")
  expect_manual_row_approx(e7b, "^\\s*theta\\s+", c(0.0589369, 0.0527232, 1.12, 0.264, -0.0443987, 0.1622724), tol = 1e-3)

  e8a <- manual_section(res, "EX8A", "EX8B")
  expect_manual_row_approx(e8a, "^\\s*theta\\s+", c(0.134, -0.061, 0.328), tol = 2e-3)
  expect_manual_output_match(e8a, "Test of theta = 0:\\s+t\\(9\\) =\\s+1\\.26\\s+Prob > \\|t\\| =\\s+0\\.2401")

  e8b <- manual_section(res, "EX8B")
  expect_manual_output_match(e8b, "exp\\(ES\\)")
  expect_manual_row_approx(e8b, "^\\s*exp\\(theta\\)\\s+", c(1.143, 0.928, 1.407), tol = 2e-3)
  expect_manual_output_match(e8b, "Sorted by:\\s+_meta_weight")
})

test_that("meta summarize example 9: subgroup analysis (1 and 2 variables)", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "keep in 1/10",
      "quietly meta update, nometashow",
      'display "EX9A"',
      "meta summarize, subgroup(week1)",
      'display "QB=" r(Q_b)',
      'display "DFQB=" r(df_Q_b)',
      'display "PQB=" r(p_Q_b)',
      'display "EX9B"',
      "meta summarize, subgroup(week1 tester)"
    ),
    data = "pupiliqset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e9a <- manual_section(res, "EX9A", "EX9B")
  expect_manual_output_match(e9a, "Group:\\s+week1")
  expect_manual_row_approx(e9a, "^\\s*<= 1 week\\s+", c(3, 7.14, 0.068, 0.095, 57.03, 2.33), tol = 5e-2)
  expect_manual_row_approx(e9a, "^\\s*> 1 week\\s+", c(5, 3.53, 0.618, 0.000, 0.00, 1.00), tol = 5e-2)
  expect_manual_output_match(e9a, "Q_b = chi2\\(1\\) =\\s+8\\.18\\s+Prob > Q_b =\\s+0\\.004")
  expect_manual_num_approx(res, "QB", 8.18, tol = 2e-2)
  expect_manual_num_approx(res, "DFQB", 1, tol = 1e-12)
  expect_manual_num_approx(res, "PQB", 0.004, tol = 2e-3)

  e9b <- manual_section(res, "EX9B")
  expect_manual_row_approx(e9b, "^\\s*<= 1 week\\s+", c(4, 0.581, 0.174, 0.989, 0.005), tol = 2e-2)
  expect_manual_row_approx(e9b, "^\\s*> 1 week\\s+", c(6, -0.033, -0.137, 0.071, 0.535), tol = 2e-2)
  expect_manual_row_approx(e9b, "^\\s*Aware\\s+", c(7, 0.059, -0.129, 0.247, 0.535), tol = 2e-2)
  expect_manual_row_approx(e9b, "^\\s*Blind\\s+", c(3, 0.316, -0.206, 0.837, 0.235), tol = 2e-2)
  expect_manual_row_approx(e9b, "^\\s*week1\\s+", c(1, 8.18, 0.004), tol = 2e-2)
  expect_manual_row_approx(e9b, "^\\s*tester\\s+", c(1, 0.82, 0.365), tol = 2e-2)
})

test_that("meta summarize examples 10-11: correlations and single proportion transforms", {
  res <- run_manual_example(
    c(
      'use "adherence.dta", clear',
      "meta esize rho n, fisherz studylabel(studylbl) nometashow",
      'display "EX10A"',
      "meta summarize",
      'display "TANH=" tanh(r(theta))',
      'display "TANH_LB=" tanh(r(ci_lb))',
      'display "TANH_UB=" tanh(r(ci_ub))',
      'display "EX10B"',
      "meta summarize, correlation",
      'use "miller1978.dta", clear',
      "meta esize ndeaths pensize",
      'display "EX11A"',
      "meta summarize, proportion",
      'display "EX11B"',
      "meta summarize, transform(invftukey, ivariance)",
      'display "EX11C"',
      "meta summarize, transform(invftukey, ivariance) citype(wilson)"
    ),
    data = c("adherence", "miller1978")
  )

  expect_identical(res$status, 0L, info = res$output)

  e10a <- manual_section(res, "EX10A", "EX10B")
  expect_manual_output_match(e10a, "tau2\\s+=\\s+0\\.0081")
  expect_manual_output_match(e10a, "I2 \\(%\\)\\s+=\\s+61\\.73")
  expect_manual_output_match(e10a, "H2\\s+=\\s+2\\.61")
  expect_manual_row_approx(e10a, "^\\s*theta\\s+", c(0.150, 0.088, 0.212), tol = 2e-3)
  expect_manual_output_match(e10a, "Test of theta = 0:\\s+z =\\s+4\\.75\\s+Prob > \\|z\\| =\\s+0\\.0000")
  expect_manual_output_match(e10a, "Test of homogeneity:\\s+Q = chi2\\(15\\) =\\s+38\\.16\\s+Prob > Q =\\s+0\\.0009")
  expect_manual_num_approx(res, "TANH", 0.14880413, tol = 2e-4)
  expect_manual_num_approx(res, "TANH_LB", 0.08783366, tol = 2e-4)
  expect_manual_num_approx(res, "TANH_UB", 0.20866384, tol = 2e-4)

  e10b <- manual_section(res, "EX10B", "EX11A")
  expect_manual_row_approx(e10b, "tanh\\(theta\\)", c(0.149, 0.088, 0.209), tol = 2e-3)

  e11a <- manual_section(res, "EX11A", "EX11B")
  expect_manual_row_approx(e11a, "^\\s*Study 1\\s+", c(0.273, 0.044, 0.579, 20.18), tol = 1e-2)
  expect_manual_row_approx(e11a, "^\\s*Study 4\\s+", c(0.167, 0.145, 0.586, 11.40), tol = 1e-2)
  expect_manual_row_approx(e11a, "invftukey\\(theta\\)", c(0.360, 0.230, 0.499), tol = 2e-3)
  expect_manual_output_match(e11a, "Test of theta = 0:\\s+z =\\s+7\\.67\\s+Prob > \\|z\\| =\\s+0\\.0000")
  expect_manual_output_match(e11a, "Test of homogeneity:\\s+Q = chi2\\(3\\) =\\s+2\\.18\\s+Prob > Q =\\s+0\\.5368")

  e11b <- manual_section(res, "EX11B", "EX11C")
  expect_manual_row_approx(e11b, "invftukey\\(theta\\)", c(0.369, 0.247, 0.499), tol = 2e-3)
  expect_manual_output_match(e11b, "Test of theta = 0:\\s+z =\\s+8\\.89")

  e11c <- manual_section(res, "EX11C")
  expect_manual_output_match(e11c, "Wilson")
  expect_manual_row_approx(e11c, "^\\s*Study 1\\s+", c(0.273, 0.097, 0.566, 20.18), tol = 1e-2)
  expect_manual_row_approx(e11c, "^\\s*Study 4\\s+", c(0.167, 0.030, 0.564, 11.40), tol = 1e-2)
  expect_manual_row_approx(e11c, "invftukey\\(theta\\)", c(0.369, 0.247, 0.499), tol = 2e-3)
})

test_that("meta summarize examples 12-13: cumulative and leave-one-out meta-analysis", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      "keep in 1/10",
      "quietly meta update, nometashow",
      'display "EX12A"',
      "meta summarize, cumulative(year)",
      'display "EX12B"',
      "meta summarize, cumulative(year, by(week1) descending)",
      'display "EX13"',
      "meta summarize, leaveoneout sort(se)"
    ),
    data = "pupiliqset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e12a <- manual_section(res, "EX12A", "EX12B")
  expect_manual_output_match(e12a, "Cumulative meta-analysis summary")
  expect_manual_row_approx(e12a, "Conn et al\\., 1968", c(0.120, -0.168, 0.408, 0.414, 1968), tol = 2e-3)
  expect_manual_row_approx(e12a, "Rosenthal et al\\., 1974", c(0.134, -0.075, 0.342, 0.208, 1974), tol = 2e-3)

  e12b <- manual_section(res, "EX12B", "EX13")
  expect_manual_output_match(e12b, "Stratified cumulative meta-analysis summary")
  expect_manual_row_approx(e12b, "Kester, 1969", c(0.581, 0.174, 0.989, 0.005, 1969), tol = 2e-3)
  expect_manual_row_approx(e12b, "Conn et al\\., 1968", c(-0.033, -0.137, 0.071, 0.535, 1968), tol = 2e-3)

  e13 <- manual_section(res, "EX13")
  expect_manual_output_match(e13, "Leave-one-out meta-analysis summary")
  expect_manual_row_approx(e13, "Evans & Rosenthal, 1969", c(0.172, -0.073, 0.418, 0.169), tol = 2e-3)
  expect_manual_row_approx(e13, "Maxwell, 1970", c(0.021, -0.076, 0.119, 0.665), tol = 2e-3)
  expect_manual_row_approx(e13, "^\\s*theta\\s+", c(0.134, -0.075, 0.342, 0.208), tol = 2e-3)
})

test_that("meta summarize audit hardening: efficacy CI order, sort(se), mhaenszel/peto subsets", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      'display "EFF"',
      "meta summarize, transform(Vaccine efficacy: efficacy)",
      'display "SORT_SE"',
      "meta summarize, sort(se)",
      'display "MH_SUB"',
      "meta summarize, common(mhaenszel) subgroup(alloc)",
      'display "MH_LOO"',
      "meta summarize, common(mhaenszel) leaveoneout",
      'display "PETO_SUB"',
      "meta summarize, common(peto) subgroup(alloc)"
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)

  eff <- manual_section(res, "EFF", "SORT_SE")
  eff_row <- grep("^\\s*theta\\s+", eff$lines, value = TRUE)[1]
  en <- as.numeric(regmatches(eff_row, gregexpr("-?\\d+\\.\\d+", eff_row))[[1]])
  expect_true(en[2] < en[1] && en[1] < en[3], info = eff_row)

  sort_se <- manual_section(res, "SORT_SE", "MH_SUB")
  study_rows <- grep("\\|\\s+-?\\d+\\.\\d+\\s+-?\\d+\\.\\d+\\s+-?\\d+\\.\\d+\\s+\\d+\\.\\d+", sort_se$lines, value = TRUE)
  widths <- sapply(study_rows, function(ln) {
    v <- as.numeric(regmatches(ln, gregexpr("-?\\d+\\.\\d+", ln))[[1]])
    v[3] - v[2]
  })
  expect_true(all(diff(widths) >= -2e-3))

  mh_sub <- manual_section(res, "MH_SUB", "MH_LOO")
  mh_thetas <- sapply(grep("^\\s*theta\\s+", mh_sub$lines, value = TRUE), function(ln) {
    as.numeric(regmatches(ln, gregexpr("-?\\d+\\.\\d+", ln))[[1]][1])
  })
  expect_length(mh_thetas, 4L)
  expect_true(length(unique(round(mh_thetas, 3))) >= 3L)

  mh_loo <- manual_section(res, "MH_LOO", "PETO_SUB")
  mh_loo_vals <- sapply(grep("\\|\\s+-?\\d+\\.\\d+", mh_loo$lines, value = TRUE), function(ln) {
    as.numeric(regmatches(ln, gregexpr("-?\\d+\\.\\d+", ln))[[1]][1])
  })
  expect_true(length(unique(round(mh_loo_vals, 3))) >= 5L)

  peto_sub <- manual_section(res, "PETO_SUB")
  peto_thetas <- sapply(grep("^\\s*theta\\s+", peto_sub$lines, value = TRUE), function(ln) {
    as.numeric(regmatches(ln, gregexpr("-?\\d+\\.\\d+", ln))[[1]][1])
  })
  expect_length(peto_thetas, 4L)
  expect_true(length(unique(round(peto_thetas, 3))) >= 3L)
})
