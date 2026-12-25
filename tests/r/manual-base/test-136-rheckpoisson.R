# Stata 19 Base Reference Manual — heckpoisson
# https://www.stata.com/manuals/rheckpoisson.pdf
#
# Example 1 fits a Poisson model with endogenous sample selection on patent.dta:
#   tabulate npatents applied, missing
#   heckpoisson npatents expenditure i.tech,
#       select(applied = expenditure size i.tech)
#
# Example 2 replays the model with incidence-rate ratios:
#   heckpoisson, irr

test_that("heckpoisson: manual example 1 Poisson model with sample selection", {
  res <- run_manual_example(
    c(
      'use "patent.dta", clear',
      "tabulate npatents applied, missing",
      "heckpoisson npatents expenditure i.tech, select(applied = expenditure size i.tech)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_SIGMA=" e(sigma)',
      'display "E_LL=" e(ll)'
    ),
    data = "patent"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "0\\s+0\\s+1,127\\s+1,127")
  expect_manual_output_match(res, "1\\s+0\\s+1,455\\s+1,455")
  expect_manual_output_match(res, "\\.\\s+4,425\\s+0\\s+4,425")
  expect_manual_output_match(res, "Total\\s+4,425\\s+5,575\\s+10,000")

  expect_manual_output_match(res, "Poisson regression with endogenous selection\\s+Number of obs\\s+=\\s+10,000")
  expect_manual_output_match(res, "\\(25 quadrature points\\)\\s+Selected\\s+=\\s+5,575")
  expect_manual_output_match(res, "Nonselected =\\s+4,425")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+443\\.90")
  expect_manual_output_match(res, "Log likelihood = -17440\\.44\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "npatents")
  expect_manual_output_match(res, "expenditure\\s+\\.497821\\s+\\.0507866\\s+9\\.80\\s+0\\.000\\s+\\.398281\\s+\\.597361")
  expect_manual_output_match(res, "IT sector\\s+\\.5833501\\s+\\.0300366\\s+19\\.42\\s+0\\.000\\s+\\.5244795\\s+\\.6422207")
  expect_manual_output_match(res, "_cons\\s+-\\s*1\\.855143\\s+\\.208204\\s+-8\\.91\\s+0\\.000\\s+-\\s*2\\.263216\\s+-\\s*1\\.447071")

  expect_manual_output_match(res, "applied")
  expect_manual_output_match(res, "expenditure\\s+\\.1369954\\s+\\.0447339\\s+3\\.06\\s+0\\.002\\s+\\.0493185\\s+\\.2246723")
  expect_manual_output_match(res, "size\\s+\\.2774201\\s+\\.0469132\\s+5\\.91\\s+0\\.000\\s+\\.1854718\\s+\\.3693683")
  expect_manual_output_match(res, "IT sector\\s+\\.2750208\\s+\\.0277032\\s+9\\.93\\s+0\\.000\\s+\\.2207236\\s+\\.329318")
  expect_manual_output_match(res, "_cons\\s+-\\s*1\\.660778\\s+\\.2631227\\s+-6\\.31\\s+0\\.000\\s+-\\s*2\\.176489\\s+-\\s*1\\.145066")

  expect_manual_output_match(res, "/athrho\\s+1\\.161677\\s+\\.2847896\\s+4\\.08\\s+0\\.000\\s+\\.6034999\\s+1\\.719855")
  expect_manual_output_match(res, "/lnsigma\\s+-\\s*\\.3029685\\s+\\.0499674\\s+-6\\.06\\s+0\\.000\\s+-\\s*\\.4009028\\s+-\\s*\\.2050342")
  expect_manual_output_match(res, "rho\\s+\\.8215857\\s+\\.0925557\\s+\\.5395353\\s+\\.9378455")
  expect_manual_output_match(res, "sigma\\s+\\.7386224\\s+\\.036907\\s+\\.6697151\\s+\\.8146195")
  expect_manual_output_match(res, "Wald test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) =\\s+16\\.64\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 10000)
  expect_equal(manual_num(res, "E_NSEL"), 5575)
  expect_equal(manual_num(res, "E_NNONSEL"), 4425)
  expect_equal(manual_num(res, "E_RHO"), 0.8215857, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_SIGMA"), 0.7386224, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_LL"), -17440.44, tolerance = 5e-3)
})

test_that("heckpoisson: manual example 2 incidence-rate ratio replay", {
  res <- run_manual_example(
    c(
      'use "patent.dta", clear',
      "heckpoisson npatents expenditure i.tech, select(applied = expenditure size i.tech)",
      "heckpoisson, irr"
    ),
    data = "patent"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "npatents\\s+IRR\\s+Std\\. err\\.")
  expect_manual_output_match(res, "expenditure\\s+1\\.645133\\s+\\.0835508\\s+9\\.80\\s+0\\.000\\s+1\\.489262\\s+1\\.817316")
  expect_manual_output_match(res, "IT sector\\s+1\\.792032\\s+\\.0538265\\s+19\\.42\\s+0\\.000\\s+1\\.689579\\s+1\\.900697")
  expect_manual_output_match(res, "_cons\\s+\\.1564305\\s+\\.0325695\\s+-8\\.91\\s+0\\.000\\s+\\.1040154\\s+\\.2352583")
  expect_manual_output_match(res, "Note: Estimates are transformed only in the first equation to incidence-rate")
  expect_manual_output_match(res, "ratios\\.")
  expect_manual_output_match(res, "Note: _cons estimates baseline incidence rate\\.")
})

test_that("heckpoisson: R oracle validates patent tabulation and exp transforms", {
  p <- as.data.frame(haven::read_dta(manual_data_path("patent")))
  expect_equal(dim(p), c(10000, 5))
  tab <- xtabs(~ applied + npatents, data = p, addNA = TRUE)
  expect_equal(sum(p$applied == 0, na.rm = TRUE), 4425)
  expect_equal(sum(p$applied == 1, na.rm = TRUE), 5575)
  expect_equal(sum(p$npatents == 0 & p$applied == 1, na.rm = TRUE), 1127)
  expect_equal(sum(is.na(p$npatents)), 4425)

  expect_equal(exp(0.497821), 1.645133, tolerance = 1e-6)
  expect_equal(exp(0.5833501), 1.792032, tolerance = 1e-6)
  expect_equal(exp(-1.855143), 0.1564305, tolerance = 1e-6)
})
