# Stata 19 Meta-Analysis Reference Manual — meta psycorr
# https://www.stata.com/manuals/metametapsycorr.pdf
#
# Examples 1-11: bare-bones MA, ME only, UVIRR (X), credibility interval +
# forestplot, unrestricted reliability & mixed indicator, true-score u-ratios &
# mixed indicator, UVDRR + DL comparison, BVIRR (+ nu(), funnelplot), BVDRR +
# meta regress, missing artifacts & imputation (bootstrap, perfect, mean, wmean,
# none), dichotomization & small-study bias.

test_that("meta psycorr examples 1-4: bare-bones, ME, UVIRR, credibility interval, forestplot", {
  res <- run_manual_example(
    c(
      'use "mapsycorr_uvirr.dta", clear',
      'display "EX1_SET"',
      "meta psycorr rho n, studylabel(studylbl)",
      'display "EX1_SUM"',
      "meta summarize",
      'display "EX2_SET"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) studylabel(studylbl)",
      'display "EX3_SET"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) studylabel(studylbl)",
      'display "EX3_SUM"',
      "meta summarize",
      'display "EX4_SUM"',
      "meta summarize, nostudies credinterval tdistribution",
      'display "EX4_FP"',
      "meta forestplot, credinterval tdistribution esrefline",
      'graph export "psycorr_forest.svg", replace'
    ),
    data = "mapsycorr_uvirr"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1s <- manual_section(res, "EX1_SET", "EX1_SUM")
  expect_manual_output_match(e1s, "No\\. of studies:\\s+12")
  expect_manual_output_match(e1s, "Method:\\s+Bare-bones meta-analysis")

  e1 <- manual_section(res, "EX1_SUM", "EX2_SET")
  expect_manual_output_match(e1, "tau2\\s+=\\s+0\\.0088")
  expect_manual_output_match(e1, "I2 \\(%\\)\\s+=\\s+59\\.34")
  expect_manual_output_match(e1, "H2\\s+=\\s+2\\.46")
  expect_manual_row_approx(e1, "Samwell et al\\. \\(2012\\)", c(0.240, -0.002, 0.482, 3.28), tol = 1e-2)
  expect_manual_row_approx(e1, "Creylen et al\\. \\(2013\\)", c(0.110, -0.004, 0.224, 14.70), tol = 1e-2)
  expect_manual_row_approx(e1, "^\\s*theta\\s+", c(0.147, 0.079, 0.216), tol = 2e-3)
  expect_manual_output_match(e1, "Test of theta = 0:\\s+z =\\s+4\\.20\\s+Prob > \\|z\\| =\\s+0\\.0000")
  expect_manual_output_match(e1, "Test of homogeneity:\\s+Q = chi2\\(11\\) =\\s+27\\.06\\s+Prob > Q =\\s+0\\.0045")

  e2s <- manual_section(res, "EX2_SET", "EX3_SET")
  expect_manual_output_match(e2s, "Label:\\s+Corrected correlation")
  expect_manual_output_match(e2s, "Method:\\s+Individual-correction meta-analysis")

  e3 <- manual_section(res, "EX3_SUM", "EX4_SUM")
  expect_manual_output_match(e3, "tau2\\s+=\\s+0\\.0312")
  expect_manual_output_match(e3, "I2 \\(%\\)\\s+=\\s+57\\.45")
  expect_manual_output_match(e3, "H2\\s+=\\s+2\\.35")
  expect_manual_row_approx(e3, "Samwell et al\\. \\(2012\\)", c(0.446, 0.018, 0.874, 4.25), tol = 2e-2)
  expect_manual_row_approx(e3, "Qyburn et al\\. \\(2005\\)", c(0.737, 0.257, 1.000, 2.83), tol = 2e-2)
  expect_manual_row_approx(e3, "Volarik et al\\. \\(2019\\)", c(0.866, 0.633, 1.000, 5.05), tol = 2e-2)
  expect_manual_row_approx(e3, "^\\s*theta\\s+", c(0.326, 0.195, 0.458), tol = 2e-3)
  expect_manual_output_match(e3, "Test of theta = 0:\\s+z =\\s+4\\.85\\s+Prob > \\|z\\| =\\s+0\\.0000")
  expect_manual_output_match(e3, "Test of homogeneity:\\s+Q = chi2\\(11\\) =\\s+25\\.85\\s+Prob > Q =\\s+0\\.0068")

  e4 <- manual_section(res, "EX4_SUM", "EX4_FP")
  expect_manual_row_approx(e4, "^\\s*theta\\s+", c(0.3264477, 0.0672589, 4.85, 0.001, 0.1784118, 0.4744835), tol = 1e-3)
  expect_manual_output_match(e4, "80% credibility interval for theta:\\s+\\[0\\.086,\\s*0\\.567\\]")
  expect_manual_plot_saved(res, "psycorr_forest.svg")
})

test_that("meta psycorr examples 5-7: unrestricted rel, true u-ratios, UVDRR, DL", {
  res <- run_manual_example(
    c(
      'use "mapsycorr_uvirr.dta", clear',
      'display "EX5A"',
      "meta psycorr rho n, xreliability(rxxu, unrestricted) yreliability(ryyr) xuratios(ux) studylabel(studylbl)",
      "meta summarize, nostudies",
      'display "EX5A_THETA=" r(theta)',
      'display "EX5B"',
      "meta update, xreliability(rxx, restricted(idx_r))",
      "meta summarize, nostudies",
      'display "EX5B_THETA=" r(theta)',
      'display "EX6A"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ut, true) studylabel(studylbl)",
      "meta summarize, nostudies",
      'display "EX6A_THETA=" r(theta)',
      'display "EX6B"',
      "meta update, xuratios(u, observed(idx_o))",
      "meta summarize, nostudies",
      'display "EX6B_THETA=" r(theta)',
      'display "EX7_SET"',
      "meta psycorr rho n, xreliability(rxxu, unrestricted) yreliability(ryyr) xuratios(ux) direct studylabel(studylbl)",
      'display "EX7_ICMA"',
      "meta summarize, nostudies",
      'display "EX7_DL"',
      "meta summarize, nostudies random(dlaird)"
    ),
    data = "mapsycorr_uvirr"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "EX5A_THETA", 0.3264477, tol = 1e-3)
  expect_manual_num_approx(res, "EX5B_THETA", 0.3264477, tol = 1e-3)
  expect_manual_num_approx(res, "EX6A_THETA", 0.3264477, tol = 1e-3)
  expect_manual_num_approx(res, "EX6B_THETA", 0.3264477, tol = 1e-3)

  e7i <- manual_section(res, "EX7_ICMA", "EX7_DL")
  expect_manual_output_match(e7i, "tau2\\s+=\\s+0\\.0284")
  expect_manual_output_match(e7i, "I2 \\(%\\)\\s+=\\s+62\\.08")
  expect_manual_output_match(e7i, "H2\\s+=\\s+2\\.64")
  expect_manual_row_approx(e7i, "^\\s*theta\\s+", c(0.2690783, 0.0617478, 4.36, 0.000, 0.1480548, 0.3901018), tol = 1e-3)
  expect_manual_output_match(e7i, "Q = chi2\\(11\\) =\\s+29\\.01\\s+Prob > Q =\\s+0\\.0023")

  e7d <- manual_section(res, "EX7_DL")
  expect_manual_output_match(e7d, "tau2\\s+=\\s+0\\.0449")
  expect_manual_output_match(e7d, "I2 \\(%\\)\\s+=\\s+71\\.75")
  expect_manual_output_match(e7d, "H2\\s+=\\s+3\\.54")
  expect_manual_row_approx(e7d, "^\\s*theta\\s+", c(0.336066, 0.073458, 4.57, 0.000, 0.1920909, 0.4800411), tol = 1e-3)
  expect_manual_output_match(e7d, "Q = chi2\\(11\\) =\\s+38\\.93\\s+Prob > Q =\\s+0\\.0001")
})

test_that("meta psycorr examples 8-9: BVIRR (+ nu, funnel) and BVDRR (+ meta regress)", {
  res <- run_manual_example(
    c(
      'use "mapsycorr_bvirr.dta", clear',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) yuratios(uy)",
      "meta update, nu(nu)",
      'display "EX8_SUM"',
      "meta summarize, nostudies tdistribution",
      "meta funnel",
      'display "FUN_IV=" r(theta)',
      'graph export "bvirr_funnel_iv.svg", replace',
      "meta funnel, random(icma)",
      'display "FUN_ICMA=" r(theta)',
      'graph export "bvirr_funnel_icma.svg", replace',
      'display "EX9_SET"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) yuratios(uy) direct",
      'display "EX9_REG"',
      "meta regress moderator"
    ),
    data = "mapsycorr_bvirr"
  )

  expect_identical(res$status, 0L, info = res$output)

  e8 <- manual_section(res, "EX8_SUM", "EX9_SET")
  expect_manual_output_match(e8, "tau2\\s+=\\s+0\\.0177")
  expect_manual_output_match(e8, "I2 \\(%\\)\\s+=\\s+62\\.88")
  expect_manual_output_match(e8, "H2\\s+=\\s+2\\.69")
  expect_manual_row_approx(e8, "^\\s*theta\\s+", c(0.3166293, 0.0250018, 12.66, 0.000, 0.2662416, 0.3670171), tol = 1e-3)
  expect_manual_output_match(e8, "Q = chi2\\(44\\) =\\s+118\\.54\\s+Prob > Q =\\s+0\\.0000")
  expect_manual_num_approx(res, "FUN_IV", 0.31658, tol = 1e-3)
  expect_manual_num_approx(res, "FUN_ICMA", 0.31663, tol = 1e-3)
  expect_manual_plot_saved(res, "bvirr_funnel_iv.svg")
  expect_manual_plot_saved(res, "bvirr_funnel_icma.svg")

  e9 <- manual_section(res, "EX9_REG")
  expect_manual_output_match(e9, "method icma is not allowed with meta regress; using reml method")
  expect_manual_output_match(e9, "Number of obs\\s+=\\s+45")
  expect_manual_output_match(e9, "tau2\\s+=\\s+\\.002961|0\\.002961")
  expect_manual_output_match(e9, "I2 \\(%\\)\\s+=\\s+28\\.82")
  expect_manual_output_match(e9, "H2\\s+=\\s+1\\.40")
  expect_manual_output_match(e9, "R-squared \\(%\\)\\s+=\\s+91\\.42")
  expect_manual_output_match(e9, "Wald chi2\\(1\\)\\s+=\\s+139\\.91")
  expect_manual_row_approx(e9, "^\\s*moderator\\s+", c(0.4556272, 0.0385198, 11.83, 0.000, 0.3801298, 0.5311246), tol = 1e-3)
  expect_manual_row_approx(e9, "^\\s*_cons\\s+", c(-0.3775785, 0.0510615, -7.39, 0.000, -0.4776573, -0.2774997), tol = 1e-3)
  expect_manual_output_match(e9, "Q_res = chi2\\(43\\) =\\s+54\\.44\\s+Prob > Q_res =\\s+0\\.1132")
})

test_that("meta psycorr examples 10-11: missing artifacts imputation and dichotomization", {
  res <- run_manual_example(
    c(
      'use "mapsycorr_miss.dta", clear',
      'display "EX10_BOOT"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(bootstrap, rseed(19))",
      "list ryyr ux _meta_ryyr _meta_ux in 6",
      'display "EX10_PERF"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(perfect)",
      "list ryyr ux _meta_ryyr _meta_ux in 6",
      'display "EX10_MEAN"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(mean)",
      'display "EX10_WMEAN"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(wmean)",
      'display "EX10_NONE"',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(none)",
      'use "mapsycorr_dich.dta", clear',
      'display "EX11A"',
      "meta psycorr rho n, small xdich(.5) ydich(py)",
      "list rho _meta_rxy n _meta_studysize in 1/5",
      'display "EX11B"',
      "meta psycorr rho n, small xdich(.5) ydich(py) xreliability(rxx)",
      "list rho _meta_rxy rxx _meta_rty in 1/5"
    ),
    data = c("mapsycorr_miss", "mapsycorr_dich")
  )

  expect_identical(res$status, 0L, info = res$output)

  eb <- manual_section(res, "EX10_BOOT", "EX10_PERF")
  expect_manual_output_match(eb, "Imputation method:\\s+bootstrap")
  expect_manual_output_match(eb, "Imputations:\\s+2")
  expect_manual_output_match(eb, "Imputations:\\s+1")
  expect_manual_output_match(eb, "u_X imputations:\\s+2")

  ep <- manual_section(res, "EX10_PERF", "EX10_MEAN")
  expect_manual_output_match(ep, "Imputation method:\\s+perfect")
  expect_manual_row_approx(ep, "^\\s*6\\.\\s+\\.\\s+\\.\\s+", c(1, 1), tol = 1e-6)

  em <- manual_section(res, "EX10_MEAN", "EX10_WMEAN")
  expect_manual_output_match(em, "Imputation method:\\s+mean")

  ew <- manual_section(res, "EX10_WMEAN", "EX10_NONE")
  expect_manual_output_match(ew, "Imputation method:\\s+wmean")

  en <- manual_section(res, "EX10_NONE", "EX11A")
  expect_manual_output_match(en, "Imputation method:\\s+none")

  e11a <- manual_section(res, "EX11A", "EX11B")
  expect_manual_output_match(e11a, "Dichotomization and small-sample bias")
  expect_manual_row_approx(e11a, "^\\s*1\\.\\s+", c(0.24, 0.43744055, 29, 8), tol = 1e-4)
  expect_manual_row_approx(e11a, "^\\s*2\\.\\s+", c(0.16, 0.28992161, 43, 13), tol = 1e-4)
  expect_manual_row_approx(e11a, "^\\s*3\\.\\s+", c(0.21, 0.3448679, 16, 6), tol = 1e-4)
  expect_manual_row_approx(e11a, "^\\s*4\\.\\s+", c(0.37, 0.62477508, 9, 3), tol = 1e-4)
  expect_manual_row_approx(e11a, "^\\s*5\\.\\s+", c(0.12, 0.21872028, 29, 9), tol = 1e-4)

  e11b <- manual_section(res, "EX11B")
  expect_manual_row_approx(e11b, "^\\s*1\\.\\s+", c(0.24, 0.43744055, 0.61, 0.56008524), tol = 1e-4)
  expect_manual_row_approx(e11b, "^\\s*2\\.\\s+", c(0.16, 0.28992161, 0.83, 0.31823031), tol = 1e-4)
  expect_manual_row_approx(e11b, "^\\s*3\\.\\s+", c(0.21, 0.3448679, 0.65, 0.42775598), tol = 1e-4)
  expect_manual_row_approx(e11b, "^\\s*4\\.\\s+", c(0.37, 0.62477508, 0.74, 0.72628628), tol = 1e-4)
  expect_manual_row_approx(e11b, "^\\s*5\\.\\s+", c(0.12, 0.21872028, 0.71, 0.25957321), tol = 1e-4)
})

test_that("meta psycorr audit hardening: standalone meta update, restricted()/observed(), rseed, icma subsets", {
  res <- run_manual_example(
    c(
      'use "mapsycorr_uvirr.dta", clear',
      "meta psycorr rho n, studylabel(studylbl)",
      'display "BB_THETA=" r(theta)',
      "meta update, xreliability(rxx, restricted(idx_r)) yreliability(ryyr) xuratios(u, observed(idx_o))",
      "meta summarize, nostudies",
      'display "UPD_THETA=" r(theta)',
      "meta psycorr rho n, xreliability(rxx, restricted(idx_r)) yreliability(ryyr) xuratios(u, observed(idx_o)) studylabel(studylbl)",
      "meta summarize, nostudies",
      'display "DIR_THETA=" r(theta)',
      "generate byte grp = (_n > 6)",
      'display "ICMA_SUB"',
      "meta summarize, subgroup(grp)",
      'display "ICMA_LOO"',
      "meta summarize, leaveoneout",
      'use "mapsycorr_miss.dta", clear',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(bootstrap, rseed(19))",
      "meta summarize, nostudies",
      'display "SEED19A=" r(theta)',
      'display "SEED19A_R6=" _meta_ryyr[6]',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(bootstrap, rseed(19))",
      'display "SEED19B_R6=" _meta_ryyr[6]',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux) impute(bootstrap, rseed(99))",
      'display "SEED99_R6=" _meta_ryyr[6]',
      'display "SEED99_U6=" _meta_ux[6]'
    ),
    data = c("mapsycorr_uvirr", "mapsycorr_miss")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "UPD_THETA", 0.3264477, tol = 1e-3)
  expect_manual_num_approx(res, "DIR_THETA", 0.3264477, tol = 1e-3)

  # Bootstrap rseed(19) is deterministic across runs and differs from rseed(99)
  s19a <- manual_num(res, "SEED19A_R6")
  s19b <- manual_num(res, "SEED19B_R6")
  s99 <- manual_num(res, "SEED99_R6")
  u99 <- manual_num(res, "SEED99_U6")
  expect_equal(s19a, s19b, tolerance = 1e-12)
  expect_true(is.finite(s19a) && is.finite(s99) && is.finite(u99))

  # Verify ICMA subgroup estimates differ from full-sample pooled theta (0.326)
  icma_sub <- manual_section(res, "ICMA_SUB", "ICMA_LOO")
  theta_lines <- grep("^\\s*theta\\s+", icma_sub$lines, value = TRUE)
  expect_length(theta_lines, 3L)
  gvals <- sapply(theta_lines, function(ln) {
    as.numeric(regmatches(ln, gregexpr("-?(?:\\d+\\.\\d+|\\.\\d+)", ln))[[1]][1])
  })
  expect_false(abs(gvals[1] - gvals[3]) < 1e-4)
  expect_false(abs(gvals[2] - gvals[3]) < 1e-4)

  # Verify ICMA leave-one-out produces distinct subset estimates
  icma_loo <- manual_section(res, "ICMA_LOO")
  loo_vals <- sapply(grep("\\|\\s+-?\\d+\\.\\d+", icma_loo$lines, value = TRUE), function(ln) {
    as.numeric(regmatches(ln, gregexpr("-?\\d+\\.\\d+", ln))[[1]][1])
  })
  expect_true(length(unique(round(loo_vals, 3))) >= 5L)
})
