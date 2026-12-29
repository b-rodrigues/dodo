# Stata 19 Meta-Analysis Reference Manual — meta bias
# https://www.stata.com/manuals/metametabias.pdf
#
# Examples 1-3: Egger's test (REML, with moderator i.week1), traditional Egger
# with detail matching meta regress _meta_se, fixed multiplicative tdistribution,
# Harbord's test (REML on nsaidsset), plus Peters & Begg smoke/results checks.

test_that("meta bias examples 1-2: Egger test with/without moderator and traditional detail", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      'display "EX1A"',
      "meta bias, egger",
      'display "E1A_B=" r(beta1)',
      'display "E1A_SE=" r(se)',
      'display "E1A_Z=" r(z)',
      'display "E1A_P=" r(p)',
      'display "EX1B"',
      "meta bias i.week1, egger",
      'display "E1B_B=" r(beta1)',
      'display "E1B_P=" r(p)',
      'display "EX2A"',
      "meta bias, egger traditional detail",
      'display "EX2B"',
      "meta regress _meta_se, fixed multiplicative tdistribution"
    ),
    data = "pupiliqset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1a <- manual_section(res, "EX1A", "EX1B")
  expect_manual_output_match(e1a, "Regression-based Egger test for small-study effects")
  expect_manual_output_match(e1a, "beta1\\s*=\\s+1\\.83")
  expect_manual_output_match(e1a, "SE of beta1\\s*=\\s+0\\.724")
  expect_manual_output_match(e1a, "z\\s*=\\s+2\\.53")
  expect_manual_output_match(e1a, "Prob > \\|z\\|\\s*=\\s+0\\.0115")
  expect_manual_num_approx(res, "E1A_B", 1.83, tol = 2e-2)
  expect_manual_num_approx(res, "E1A_SE", 0.724, tol = 5e-3)
  expect_manual_num_approx(res, "E1A_Z", 2.53, tol = 2e-2)
  expect_manual_num_approx(res, "E1A_P", 0.0115, tol = 2e-3)

  e1b <- manual_section(res, "EX1B", "EX2A")
  expect_manual_output_match(e1b, "Moderators:\\s+week1")
  expect_manual_output_match(e1b, "beta1\\s*=\\s+0\\.30")
  expect_manual_output_match(e1b, "SE of beta1\\s*=\\s+0\\.729")
  expect_manual_output_match(e1b, "z\\s*=\\s+0\\.41")
  expect_manual_output_match(e1b, "Prob > \\|z\\|\\s*=\\s+0\\.6839")

  e2a <- manual_section(res, "EX2A", "EX2B")
  expect_manual_output_match(e2a, "Dispersion phi\\s+=\\s+1\\.69")
  expect_manual_output_match(e2a, "Model F\\(1,\\s*17\\)\\s+=\\s+4\\.17")
  expect_manual_row_approx(e2a, "^\\s*_meta_se\\s+", c(1.627717, 0.7975212, 2.04, 0.057, -0.0549052, 3.31034), tol = 1e-3)
  expect_manual_row_approx(e2a, "^\\s*_cons\\s+", c(-0.1797108, 0.126835, -1.42, 0.175, -0.4473093, 0.0878876), tol = 1e-3)
  expect_manual_output_match(e2a, "beta1\\s*=\\s+1\\.63")
  expect_manual_output_match(e2a, "SE of beta1\\s*=\\s+0\\.798")
  expect_manual_output_match(e2a, "t\\s*=\\s+2\\.04")
  expect_manual_output_match(e2a, "Prob > \\|t\\|\\s*=\\s+0\\.0571")

  e2b <- manual_section(res, "EX2B")
  expect_manual_row_approx(e2b, "^\\s*_meta_se\\s+", c(1.627717, 0.7975212, 2.04, 0.057, -0.0549052, 3.31034), tol = 1e-3)
})

test_that("meta bias example 3: Harbord, Peters, and Begg tests on nsaidsset", {
  res <- run_manual_example(
    c(
      'use "nsaidsset.dta", clear',
      'display "HARBORD"',
      "meta bias, harbord",
      'display "H_B=" r(beta1)',
      'display "H_SE=" r(se)',
      'display "H_Z=" r(z)',
      'display "H_P=" r(p)',
      'display "PETERS"',
      "meta bias, peters",
      'display "PET_TYPE=" r(testtype)',
      'display "PET_P=" r(p)',
      'display "BEGG"',
      "meta bias, begg",
      'display "BEG_TYPE=" r(testtype)',
      'display "BEG_S=" r(score)',
      'display "BEG_Z=" r(z)',
      'display "BEG_P=" r(p)'
    ),
    data = "nsaidsset"
  )

  expect_identical(res$status, 0L, info = res$output)

  hb <- manual_section(res, "HARBORD", "PETERS")
  expect_manual_output_match(hb, "Regression-based Harbord test for small-study effects")
  expect_manual_output_match(hb, "beta1\\s*=\\s+3\\.03")
  expect_manual_output_match(hb, "SE of beta1\\s*=\\s+0\\.741")
  expect_manual_output_match(hb, "z\\s*=\\s+4\\.09")
  expect_manual_output_match(hb, "Prob > \\|z\\|\\s*=\\s+0\\.0000")
  expect_manual_num_approx(res, "H_B", 3.03, tol = 3e-2)
  expect_manual_num_approx(res, "H_SE", 0.741, tol = 5e-3)
  expect_manual_num_approx(res, "H_Z", 4.09, tol = 3e-2)

  expect_identical(manual_tag(res, "PET_TYPE"), "peters")
  expect_true(is.finite(manual_num(res, "PET_P")))
  expect_identical(manual_tag(res, "BEG_TYPE"), "begg")
  expect_true(is.finite(manual_num(res, "BEG_S")))
  expect_true(is.finite(manual_num(res, "BEG_Z")))
  expect_true(is.finite(manual_num(res, "BEG_P")))
})
