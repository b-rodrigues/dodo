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
  expect_manual_output_match(res, "IV median regression\\s+Number of obs =\\s+9,913")
  expect_manual_output_match(res, "Estimator: Inverse quantile regression\\s+Wald chi2\\(9\\) = 1289\\.75")
  expect_manual_output_match(res, "Yes\\s+5313\\.397\\s+573\\.2818\\s+9\\.27\\s+0\\.000\\s+4189\\.786\\s+6437\\.009")
  expect_manual_output_match(res, "income\\s+\\.1577512\\s+\\.0124889\\s+12\\.63\\s+0\\.000\\s+\\.1332735\\s+\\.1822289")
  expect_manual_output_match(res, "age\\s+99\\.96526\\s+8\\.561923\\s+11\\.68\\s+0\\.000\\s+83\\.1842\\s+116\\.7463")
  expect_manual_output_match(res, "familysize\\s+-\\s*197\\.8251\\s+54\\.36773\\s+-3\\.64\\s+0\\.000\\s+-\\s*304\\.3838\\s+-\\s*91\\.26627")
  expect_manual_output_match(res, "Married\\s+-\\s*1359\\.124\\s+227\\.3366\\s+-5\\.98\\s+0\\.000\\s+-\\s*1804\\.696\\s+-\\s*913\\.5528")
  expect_manual_output_match(res, "Yes\\s+22629\\.61\\s+1022\\.706\\s+22\\.13\\s+0\\.000\\s+20625\\.15\\s+24634\\.08")
  expect_manual_output_match(res, "Receives \\.\\.\\s+-\\s*693\\.8347\\s+210\\.6176\\s+-3\\.29\\s+0\\.001\\s+-\\s*1106\\.638\\s+-\\s*281\\.0317")
  expect_manual_output_match(res, "_cons\\s+-\\s*4998\\.673\\s+570\\.1315\\s+-8\\.77\\s+0\\.000\\s+-\\s*6116\\.11\\s+-\\s*3881\\.236")

  # Dual confidence interval for the endogenous variable.
  expect_manual_output_match(res, "Dual confidence interval\\s+Number of obs = 9,913")
  expect_manual_output_match(res, "Yes\\s+5313\\.397\\s+573\\.2818\\s+9\\.27\\s+0\\.000\\s+3683\\.916\\s+7304\\.986")

  # Example 2: smooth IV quantile regression.
  expect_manual_output_match(res, "Fitting smoothed IV quantile regression:")
  expect_manual_output_match(res, "Step 1: Bandwidth = 1302\\.9736\\s+GMM criterion Q\\(b\\) = 2\\.617e-08")
  expect_manual_output_match(res, "Estimator: Smoothed estimating equations\\s+Wald chi2\\(9\\) = 1243\\.05")
  expect_manual_output_match(res, "Yes\\s+5364\\.468\\s+573\\.3728\\s+9\\.36\\s+0\\.000\\s+4240\\.678\\s+6488\\.258")
  expect_manual_output_match(res, "income\\s+\\.1679934\\s+\\.013419\\s+12\\.52\\s+0\\.000\\s+\\.1416925\\s+\\.1942942")
  expect_manual_output_match(res, "age\\s+113\\.6318\\s+9\\.352867\\s+12\\.15\\s+0\\.000\\s+95\\.30052\\s+131\\.9631")
  expect_manual_output_match(res, "familysize\\s+-\\s*228\\.7766\\s+57\\.61072\\s+-3\\.97\\s+0\\.000\\s+-\\s*341\\.6916\\s+-\\s*115\\.8617")
  expect_manual_output_match(res, "_cons\\s+-\\s*5672\\.645\\s+619\\.7049\\s+-9\\.15\\s+0\\.000\\s+-\\s*6887\\.244\\s+-\\s*4458\\.045")

  # Estimates comparison.
  expect_manual_output_match(res, "Variable\\s+est_iqr\\s+est_smooth")
  expect_manual_output_match(res, "Yes\\s+5313\\.3974\\s+5364\\.468")
  expect_manual_output_match(res, "573\\.28183\\s+573\\.37279")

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
  expect_manual_output_match(res, "Wald chi2\\(81\\) = 5121\\.46")
  expect_manual_output_match(res, "q10")
  expect_manual_output_match(res, "Yes\\s+3240\\.08\\s+475\\.6184\\s+6\\.81\\s+0\\.000\\s+2307\\.885\\s+4172\\.275")
  expect_manual_output_match(res, "q90")
  expect_manual_output_match(res, "Yes\\s+15983\\.42\\s+3046\\.028\\s+5\\.25\\s+0\\.000\\s+10013\\.32\\s+21953\\.53")

  expect_manual_output_match(res, "Tests for endogenous effects\\s+Replications = 100")
  expect_manual_output_match(res, "No effect\\s+11\\.271\\s+2\\.554")
  expect_manual_output_match(res, "Constant effect\\s+5\\.395\\s+2\\.446")
  expect_manual_output_match(res, "Dominance\\s+0\\.000\\s+2\\.467")
  expect_manual_output_match(res, "Exogeneity\\s+4\\.145\\s+2\\.478")
})

test_that("ivqregress: R oracle validates assets2 dimensions and instrument structure", {
  d <- as.data.frame(haven::read_dta(manual_data_path("assets2")))
  expect_equal(dim(d), c(9913, 12))
  expect_true(all(d$p401k %in% c(0, 1)))
  expect_true(all(d$e401k %in% c(0, 1)))
  expect_equal(as.numeric(table(d$p401k)), c(7319, 2594))
  expect_equal(as.numeric(table(d$e401k)), c(6231, 3682))
  expect_true(all(c(
    "assets", "income", "age", "familysize", "married", "ira",
    "pension", "ownhome", "educ", "p401k", "e401k"
  ) %in% names(d)))
  expect_equal(range(d$assets), c(-502302, 1536798))
})
