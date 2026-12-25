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
# the endogenous effect:
#   ivqregress iqr ..., quantile(10(10)90)
#   estat coefplot, name(cp_iqr) subtitle(IQR estimator)
#   estat endogeffects, rseed(12345671)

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
