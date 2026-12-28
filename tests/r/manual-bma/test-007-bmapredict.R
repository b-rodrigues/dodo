# Stata 19 Bayesian Model Averaging Reference Manual — bmapredict
# https://www.stata.com/manuals/bmabmapredict.pdf
#
# Example 1: Prediction for BMA linear regression with fixed g
#   use ameshouses, clear
#   splitsample, generate(sample) nsplit(2) split(2 1) rseed(18)
#   generate double lsaleprice = log(saleprice)
#   generate age = yrsold - yearbuilt + 1
#   bmaregress lsaleprice i.saletype overallqual overallcond age
#     paveddrive grlivarea totalbsmtsf garagearea garagecars
#     bedroomabvgr kitchenabvgr kitchenqual bsmtqual exterqual extercond
#     fullbath halfbath fireplaces wooddecksf lotarea
#     if sample == 1, rseed(18)
#   bmapredict pmean1 if sample == 2, mean
#   generate double sqerr1 = (lsaleprice-pmean1)^2
#   summarize sqerr1

test_that("BMA manual 007 bmapredict: analytical, MCMC, and CrI predictions match manual", {
  res <- run_manual_example(
    c(
      'use "ameshouses.dta", clear',
      "splitsample, generate(sample) nsplit(2) split(2 1) rseed(18)",
      "generate double lsaleprice = log(saleprice)",
      "generate age = yrsold - yearbuilt + 1",
      "bmaregress lsaleprice i.saletype overallqual overallcond age ///",
      "  paveddrive grlivarea totalbsmtsf garagearea garagecars ///",
      "  bedroomabvgr kitchenabvgr kitchenqual bsmtqual exterqual extercond ///",
      "  fullbath halfbath fireplaces wooddecksf lotarea ///",
      "  if sample == 1, rseed(18)",
      "bmapredict pmean1 if sample == 2, mean",
      "generate double sqerr1 = (lsaleprice-pmean1)^2",
      "summarize sqerr1",
      "bmaregress, saving(hprices_bmareg1)",
      "bmacoefsample, saving(hprices_sample1) rseed(18) mcmcsize(1000) nodots",
      'display "P_SAMPLE_DTA=" fileexists("hprices_sample1.dta")',
      "bmapredict pmean1_s if sample == 2, mean mcmcsample rseed(18)",
      "summarize pmean1 pmean1_s",
      "bmapredict cril1 criu1 if sample == 2, cri rseed(18)",
      "generate cover1 = lsaleprice < criu1 & lsaleprice > cril1 if sample == 2",
      "summarize cover1"
    ),
    data = "ameshouses"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging\\s+No\\. of obs\\s+=\\s+973")
  expect_manual_output_match(res, "No\\. of predictors\\s+=\\s+27")
  expect_manual_output_match(res, "MC3 sampling")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+454")
  expect_manual_output_match(res, "For CPMP >= \\.9 =\\s+85")
  expect_manual_output_match(res, "Mean model size\\s+=\\s+11\\.435")
  expect_manual_output_match(res, "Burn-in\\s+=\\s+2,500")
  expect_manual_output_match(res, "MCMC sample size\\s+=\\s+10,000")
  expect_manual_output_match(res, "Acceptance rate\\s+=\\s+0\\.1410")
  expect_manual_output_match(res, "g: Benchmark, g = 973")
  expect_manual_output_match(res, "Shrinkage, g/\\(1\\+g\\) = 0\\.9990")
  expect_manual_output_match(res, "Mean sigma2\\s+=\\s+0?\\.027")
  expect_manual_output_match(res, "Sampling correlation = 0\\.9690")

  expect_manual_output_match(res, "overallqual\\s+\\.084876\\s+\\.0069513\\s+9\\s+1")
  expect_manual_output_match(res, "overallcond\\s+\\.0624909\\s+\\.0053748\\s+10\\s+1")
  expect_manual_output_match(res, "age\\s+-\\.0031076\\s+\\.0002871\\s+11\\s+1")

  expect_manual_output_match(res, "computing analytical posterior predictive means\\.")
  expect_manual_output_match(res, "sqerr1\\s+487\\s+\\.0177806\\s+\\.0354926\\s+1\\.24e-07\\s+\\.5608268")
  expect_manual_output_match(res, "file hprices_bmareg1\\.dta saved")
  expect_manual_output_match(res, "file hprices_sample1\\.dta saved")
  expect_equal(manual_num(res, "P_SAMPLE_DTA"), 1)
  expect_manual_output_match(res, "computing posterior predictive means using simulation\\.")
  expect_manual_output_match(res, "pmean1\\s+487\\s+12\\.03638\\s+\\.3525371\\s+11\\.10996\\s+12\\.97869")
  expect_manual_output_match(res, "pmean1_s\\s+487\\s+12\\.03606\\s+\\.3524122\\s+11\\.11674\\s+12\\.98349")
  expect_manual_output_match(res, "computing credible intervals using simulation\\.")
  expect_manual_output_match(res, "cover1\\s+487\\s+\\.9774127\\s+\\.1487364\\s+0\\s+1")
})
