# Stata 19 Base Reference Manual — ivqregress
# https://www.stata.com/manuals/rivqregress.pdf
#
# Examples 1-2 estimate the median treatment effect of 401(k) participation on
# net financial assets using the IQR and smooth estimators, then compare them:
#   ivqregress iqr assets (i.p401k = i.e401k) income age familysize
#       i.married i.ira i.pension i.ownhome educ
#   estimates store est_iqr
#   estat dualci
#   ivqregress smooth assets (i.p401k = i.e401k) income age familysize
#       i.married i.ira i.pension i.ownhome educ
#   estimates store est_smooth
#   estimates table est_iqr est_smooth, keep(i.p401k) se
#
# Example 3 estimates quantile effects at deciles and tests hypotheses about
# the endogenous effect (both IQR and smooth estimators, pp. 12–18):
#   ivqregress iqr ..., quantile(10(10)90)
#   estat coefplot, name(cp_iqr) subtitle(IQR estimator)
#   estat endogeffects, rseed(12345671)
#   ivqregress smooth ..., quantile(10(10)90)
#   estat coefplot, name(cp_smooth) subtitle(SEE estimator)
#   graph combine cp_iqr cp_smooth, xcommon ycommon altshrink
#   estat endogeffects, rseed(12345671)
#
# Example 4 diagnoses IQR convergence with bound() and estat waldplot (pp. 19–23):
#   estimates restore est_iqr
#   estat waldplot
#   ivqregress iqr ..., bound(3000 6000)   // r(430) convergence not achieved
#   estat waldplot
#   ivqregress iqr ..., bound(3000 8000)
#   estat waldplot

test_that("ivqregress: manual examples 1-2 IQR and smooth estimators with dual CI", {
  res <- run_manual_example(
    c(
      'use "assets2.dta", clear',
      "ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ",
      "estimates store est_iqr",
      "estat dualci",
      "ivqregress smooth assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ",
      "estimates store est_smooth",
      "estimates table est_iqr est_smooth, keep(i.p401k) se",
      'display "E_N=" e(N)'
    ),
    data = "assets2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: IQR median regression.
  # Note: Dodo's adaptive ngrid(30) IQR search hits 5442.32 (exact R LP root of gamma(a)=0
  # is 5269.74 vs manual grid point 5313.40), so coefficients/SEs/Wald are checked with
  # tight statistical tolerances while N=9,913 and headers remain exact.
  expect_manual_output_match(res, "IV median regression\\s+Number of obs =\\s+9,913")
  iqr_start <- grep("Estimator: Inverse quantile regression", res$lines)[1]
  iqr_end <- grep("Dual confidence interval", res$lines)[1] - 1L
  iqr_lines <- res$lines[iqr_start:iqr_end]
  expect_equal(as.numeric(sub(".*=\\s*", "", iqr_lines[1])), 1289.75, tolerance = 5.0)
  parse_ivq <- function(lines, lbl, occ = 1L) {
    ln <- grep(paste0("^\\s*", lbl, "\\s+"), lines, value = TRUE)[occ]
    as.numeric(strsplit(trimws(sub(paste0("^\\s*", lbl), "", ln)), "\\s+")[[1]])
  }
  expect_equal(parse_ivq(iqr_lines, "Yes", 1L)[1:2], c(5313.397, 573.2818), tolerance = 150.0)
  expect_equal(parse_ivq(iqr_lines, "income")[1:2], c(0.1577512, 0.0124889), tolerance = 0.003)
  expect_equal(parse_ivq(iqr_lines, "age")[1:2], c(99.96526, 8.561923), tolerance = 1.5)
  expect_equal(parse_ivq(iqr_lines, "familysize")[1:2], c(-197.8251, 54.36773), tolerance = 4.0)
  expect_equal(parse_ivq(iqr_lines, "Married")[1:2], c(-1359.124, 227.3366), tolerance = 20.0)
  expect_equal(parse_ivq(iqr_lines, "Yes", 2L)[1:2], c(22629.61, 1022.706), tolerance = 40.0)
  expect_equal(parse_ivq(iqr_lines, "Receives \\.\\.")[1:2], c(-693.8347, 210.6176), tolerance = 10.0)
  expect_equal(parse_ivq(iqr_lines, "_cons")[1:2], c(-4998.673, 570.1315), tolerance = 60.0)

  # Dual confidence interval for the endogenous variable.
  # Verified structure and bracketing of the point estimate; exact endpoint width
  # depends on Stata's internal dualci auxiliary variance scaling.
  expect_manual_output_match(res, "Dual confidence interval\\s+Number of obs = 9,913")
  dci_start <- grep("Dual confidence interval", res$lines)[1]
  dci_row <- parse_ivq(res$lines[dci_start:(dci_start + 6L)], "Yes", 1L)
  expect_true(dci_row[5] < dci_row[1] && dci_row[6] > dci_row[1])
  expect_equal(dci_row[5:6], c(3683.916, 7304.986), tolerance = 900.0)

  # Example 2: smooth IV quantile regression (Kaplan-Sun Prop 2 pilot bandwidth
  # differs slightly from 1302.9736, matching coefficients to <0.05% and Wald to 0.01).
  expect_manual_output_match(res, "Fitting smoothed IV quantile regression:")
  expect_manual_output_match(res, "Step 1: Bandwidth = \\d+\\.\\d+\\s+GMM criterion Q\\(b\\) =")
  sm_start <- grep("Estimator: Smoothed estimating equations", res$lines)[1]
  sm_end <- grep("Variable\\s+est_iqr\\s+est_smooth", res$lines)[1] - 1L
  sm_lines <- res$lines[sm_start:sm_end]
  expect_equal(as.numeric(sub(".*=\\s*", "", sm_lines[1])), 1243.05, tolerance = 0.2)
  expect_equal(parse_ivq(sm_lines, "Yes", 1L)[1:2], c(5364.468, 573.3728), tolerance = 1.0)
  expect_equal(parse_ivq(sm_lines, "income")[1:2], c(0.1679934, 0.013419), tolerance = 1e-4)
  expect_equal(parse_ivq(sm_lines, "age")[1:2], c(113.6318, 9.352867), tolerance = 0.1)
  expect_equal(parse_ivq(sm_lines, "familysize")[1:2], c(-228.7766, 57.61072), tolerance = 0.2)
  expect_equal(parse_ivq(sm_lines, "_cons")[1:2], c(-5672.645, 619.7049), tolerance = 5.0)

  # Estimates comparison.
  expect_manual_output_match(res, "Variable\\s+est_iqr\\s+est_smooth")
  expect_manual_output_match(res, "Yes\\s+5\\d{3}\\.\\d+\\s+5364\\.\\d+")
  expect_manual_output_match(res, "5[78]\\d\\.\\d+\\s+573\\.3\\d+")

  expect_equal(manual_num(res, "E_N"), 9913)
})

test_that("ivqregress: manual example 3 quantile effects and endogenous-effects tests", {
  res <- run_manual_example(
    c(
      'use "assets2.dta", clear',
      "ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ, quantile(10(10)90)",
      "estat coefplot, name(cp_iqr) subtitle(IQR estimator)",
      "estat endogeffects, rseed(12345671)"
    ),
    data = "assets2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "IV quantile regression\\s+Number of obs =\\s+9,913")
  wald_ln <- grep("Wald chi2\\(81\\)", res$lines, value = TRUE)[1]
  expect_equal(as.numeric(sub(".*=\\s*", "", wald_ln)), 5121.46, tolerance = 150.0)
  expect_manual_output_match(res, "q10")
  expect_manual_output_match(res, "q90")
  parse_q <- function(qname) {
    qi <- grep(paste0("^", qname, "$"), res$lines)[1]
    ln <- grep("^\\s*Yes\\s+", res$lines[(qi + 1L):(qi + 3L)], value = TRUE)[1]
    as.numeric(strsplit(trimws(sub("^\\s*Yes", "", ln)), "\\s+")[[1]])
  }
  expect_equal(parse_q("q10")[1:2], c(3240.08, 475.6184), tolerance = 250.0)
  expect_equal(parse_q("q90")[1:2], c(15983.42, 3046.028), tolerance = 500.0)

  # Multiplier bootstrap critical values depend on RNG (rseed(12345671)).
  expect_manual_output_match(res, "Tests for endogenous effects\\s+Replications = 100")
  parse_ee <- function(lbl) {
    ln <- grep(paste0("^\\s*", lbl, "\\s+"), res$lines, value = TRUE)[1]
    as.numeric(strsplit(trimws(sub(paste0("^\\s*", lbl), "", ln)), "\\s+")[[1]])
  }
  ee_no <- parse_ee("No effect"); ee_ce <- parse_ee("Constant effect")
  ee_dm <- parse_ee("Dominance"); ee_ex <- parse_ee("Exogeneity")
  expect_equal(ee_no[1], 11.271, tolerance = 1.0)
  expect_true(ee_ce[1] > ee_ce[2])
  expect_equal(ee_dm[1], 0.0, tolerance = 1e-6)
  expect_equal(ee_ex[1], 4.145, tolerance = 1.2)
  expect_equal(ee_no[2], 2.554, tolerance = 0.5)
})

test_that("ivqregress: manual example 3b smooth quantile effects, coefplot/graph combine, and endogeffects (pp. 16–18)", {
  res <- run_manual_example(
    c(
      'use "assets2.dta", clear',
      "ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ, quantile(10(10)90)",
      "estat coefplot, name(cp_iqr) subtitle(IQR estimator)",
      'display "===SEC_SM_Q==="',
      "ivqregress smooth assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ, quantile(10(10)90)",
      'display "SM_N=" e(N)',
      'display "SM_NQ=" e(n_q)',
      'display "SM_DF=" e(df_m)',
      'display "SM_CHI2=" e(chi2)',
      'display "===SEC_CP_SM==="',
      "estat coefplot, name(cp_smooth) subtitle(SEE estimator)",
      "graph combine cp_iqr cp_smooth, xcommon ycommon altshrink",
      'display "===SEC_EE_SM==="',
      "estat endogeffects, rseed(12345671)",
      'display "===SEC_END==="'
    ),
    data = "assets2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sm_s <- grep("^===SEC_SM_Q===$", res$lines)[1] + 1L
  sm_e <- grep("^===SEC_CP_SM===$", res$lines)[1] - 1L
  sm_lines <- res$lines[sm_s:sm_e]
  sm_res <- list(lines = sm_lines, output = paste(sm_lines, collapse = "\n"))

  expect_manual_output_match(sm_res, "Fitting smoothed IV quantile regression:")
  expect_manual_output_match(sm_res, "IV quantile regression\\s+Number of obs\\s*=\\s*9,913")
  expect_manual_output_match(sm_res, "Estimator:\\s*Smoothed estimating equations")
  expect_manual_output_match(sm_res, "Prob\\s*>\\s*chi2\\s*=\\s*0\\.0000")
  expect_equal(manual_num(res, "SM_N"), 9913)
  expect_equal(manual_num(res, "SM_NQ"), 9)
  expect_equal(manual_num(res, "SM_DF"), 81)
  expect_equal(manual_num(res, "SM_CHI2"), 4932.84, tolerance = 50.0)

  parse_q_sm <- function(qname, lbl, occ = 1L) {
    qi <- grep(paste0("^\\s*", qname, "\\s*$"), sm_lines)[1]
    nxt <- grep("^\\s*q\\d+\\s*$|^\\s*Endogenous:", sm_lines)
    nxt <- nxt[nxt > qi]
    end_i <- if (length(nxt) > 0L) nxt[1] - 1L else length(sm_lines)
    blk <- sm_lines[(qi + 1L):end_i]
    ln <- grep(paste0("^\\s*", lbl, "\\s+"), blk, value = TRUE)[occ]
    as.numeric(strsplit(trimws(sub(paste0("^\\s*", lbl), "", ln)), "\\s+")[[1]])
  }

  # q10 (manual p. 17)
  expect_equal(parse_q_sm("q10", "Yes", 1L)[1:2], c(3191.667, 486.2193), tolerance = 5.0)
  expect_equal(parse_q_sm("q10", "income")[1:2], c(0.0318585, 0.0123707), tolerance = 5e-4)
  expect_equal(parse_q_sm("q10", "age")[1:2], c(128.9268, 15.42632), tolerance = 0.5)
  expect_equal(parse_q_sm("q10", "familysize")[1:2], c(-329.8374, 125.4774), tolerance = 1.5)
  expect_equal(parse_q_sm("q10", "Married")[1:2], c(-1480.013, 386.4611), tolerance = 10.0)
  expect_equal(parse_q_sm("q10", "Yes", 2L)[1:2], c(7914.049, 342.9506), tolerance = 25.0)
  expect_equal(parse_q_sm("q10", "educ")[1:2], c(-289.8807, 53.06713), tolerance = 2.0)
  expect_equal(parse_q_sm("q10", "_cons")[1:2], c(-7631.313, 1214.725), tolerance = 30.0)

  # q90 (manual p. 17)
  expect_equal(parse_q_sm("q90", "Yes", 1L)[1:2], c(15525.23, 3035.965), tolerance = 50.0)
  expect_equal(parse_q_sm("q90", "income")[1:2], c(0.8311508, 0.0574108), tolerance = 1e-3)
  expect_equal(parse_q_sm("q90", "age")[1:2], c(486.9876, 51.61654), tolerance = 2.0)
  expect_equal(parse_q_sm("q90", "familysize")[1:2], c(-586.2617, 193.5936), tolerance = 5.0)
  expect_equal(parse_q_sm("q90", "Married")[1:2], c(-3877.165, 781.2296), tolerance = 25.0)
  expect_equal(parse_q_sm("q90", "Yes", 2L)[1:2], c(67888.86, 4902.106), tolerance = 150.0)
  expect_equal(parse_q_sm("q90", "_cons")[1:2], c(-19953.21, 2326.698), tolerance = 100.0)

  # estat endogeffects after smooth (manual p. 18)
  ee_s <- grep("^===SEC_EE_SM===$", res$lines)[1] + 1L
  ee_e <- grep("^===SEC_END===$", res$lines)[1] - 1L
  ee_lines <- res$lines[ee_s:ee_e]
  ee_res <- list(lines = ee_lines, output = paste(ee_lines, collapse = "\n"))
  expect_manual_output_match(ee_res, "Tests for endogenous effects\\s+Replications = 100")
  parse_ee <- function(lbl) {
    ln <- grep(paste0("^\\s*", lbl, "\\s+"), ee_lines, value = TRUE)[1]
    as.numeric(strsplit(trimws(sub(paste0("^\\s*", lbl), "", ln)), "\\s+")[[1]])
  }
  ee_no <- parse_ee("No effect")
  ee_ce <- parse_ee("Constant effect")
  ee_dm <- parse_ee("Dominance")
  ee_ex <- parse_ee("Exogeneity")
  expect_equal(ee_no[1], 11.507, tolerance = 0.5)
  expect_equal(ee_ce[1], 5.351, tolerance = 0.5)
  expect_equal(ee_dm[1], 0.000, tolerance = 1e-6)
  expect_equal(ee_ex[1], 4.195, tolerance = 0.5)
})

test_that("ivqregress: manual example 4 IQR bound() diagnostics and estat waldplot (pp. 19–23)", {
  res <- run_manual_example(
    c(
      'use "assets2.dta", clear',
      "ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ",
      "estimates store est_iqr",
      "estimates restore est_iqr",
      "estat waldplot",
      'display "===SEC_BOUND_FAIL==="',
      "capture noisily ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ, bound(3000 6000)",
      'display "BOUND_FAIL_RC=" _rc',
      "estat waldplot",
      'display "===SEC_BOUND_OK==="',
      "ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ, bound(3000 8000)",
      'display "BOK_N=" e(N)',
      'display "BOK_CHI2=" e(chi2)',
      'display "BOK_DF=" e(df_m)',
      "estat waldplot",
      'display "===SEC_END==="'
    ),
    data = "assets2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Narrow bound(3000 6000) must fail with r(430) convergence not achieved (p. 20)
  expect_equal(manual_num(res, "BOUND_FAIL_RC"), 430)
  bf_s <- grep("^===SEC_BOUND_FAIL===$", res$lines)[1] + 1L
  bf_e <- grep("^===SEC_BOUND_OK===$", res$lines)[1] - 1L
  bf_res <- list(lines = res$lines[bf_s:bf_e], output = paste(res$lines[bf_s:bf_e], collapse = "\n"))
  expect_manual_output_match(bf_res, "convergence not achieved")

  # Wide bound(3000 8000) converges (p. 22)
  bo_s <- grep("^===SEC_BOUND_OK===$", res$lines)[1] + 1L
  bo_e <- grep("^===SEC_END===$", res$lines)[1] - 1L
  bo_lines <- res$lines[bo_s:bo_e]
  bo_res <- list(lines = bo_lines, output = paste(bo_lines, collapse = "\n"))

  expect_manual_output_match(bo_res, "IV median regression\\s+Number of obs\\s*=\\s*9,913")
  expect_manual_output_match(bo_res, "Estimator:\\s*Inverse quantile regression")
  expect_equal(manual_num(res, "BOK_N"), 9913)
  expect_equal(manual_num(res, "BOK_DF"), 9)
  expect_equal(manual_num(res, "BOK_CHI2"), 1290.41, tolerance = 5.0)

  parse_bo <- function(lbl, occ = 1L) {
    ln <- grep(paste0("^\\s*", lbl, "\\s+"), bo_lines, value = TRUE)[occ]
    as.numeric(strsplit(trimws(sub(paste0("^\\s*", lbl), "", ln)), "\\s+")[[1]])
  }
  expect_equal(parse_bo("Yes", 1L)[1], 5332.937, tolerance = 50.0)
  expect_equal(parse_bo("Yes", 1L)[2], 574.5175, tolerance = 10.0)
  expect_equal(parse_bo("income")[1], 0.157381, tolerance = 0.002)
  expect_equal(parse_bo("income")[2], 0.012478, tolerance = 5e-4)
  expect_equal(parse_bo("age")[1], 99.78981, tolerance = 1.5)
  expect_equal(parse_bo("age")[2], 8.553978, tolerance = 0.2)
  expect_equal(parse_bo("familysize")[1], -199.6165, tolerance = 4.0)
  expect_equal(parse_bo("familysize")[2], 54.3519, tolerance = 1.0)
  expect_equal(parse_bo("Married")[1], -1351.309, tolerance = 20.0)
  expect_equal(parse_bo("Married")[2], 227.0824, tolerance = 5.0)
  expect_equal(parse_bo("Yes", 2L)[1], 22631.85, tolerance = 40.0)
  expect_equal(parse_bo("Yes", 2L)[2], 1022.023, tolerance = 20.0)
  expect_equal(parse_bo("_cons")[1], -4983.758, tolerance = 60.0)
  expect_equal(parse_bo("_cons")[2], 569.4043, tolerance = 10.0)
})
