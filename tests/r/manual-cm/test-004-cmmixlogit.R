# Stata 19 Choice Models Reference Manual — cmmixlogit
# https://www.stata.com/manuals/cmcmmixlogit.pdf

test_that("CM manual 004 cmmixlogit: example 1 normal random coef, intpoints(1000), margins", {
  res <- run_manual_example(
    c(
      'use "inschoice.dta", clear',
      "list in 1/10, sepby(id) abbreviate(10)",
      "cmset id insurance",
      'display "EX1_DEFAULT"',
      "cmmixlogit choice premium, random(deductible)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_INTPTS=" e(intpoints)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "E_CHI2_C=" %16.10f e(chi2_c)',
      'display "E_P_C=" %16.10f e(p_c)',
      'display "EX1_1000"',
      "cmmixlogit choice premium, random(deductible) intpoints(1000)",
      'display "E2_INTPTS=" e(intpoints)',
      'display "E2_LL=" %16.10f e(ll)',
      'display "EX1_MARGINS"',
      "margins",
      'display "EX1_MARGINS_AT"',
      "margins, at(premium=generate(premium*1.10)) alternative(HCorp)"
    ),
    data = "inschoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_DEFAULT", "EX1_1000")
  expect_manual_output_match(s1, "Mixed logit choice model")
  expect_manual_output_match(s1, "Number of obs\\s*=\\s*1,250")
  expect_manual_output_match(s1, "Number of cases\\s*=\\s*250")
  expect_manual_output_match(s1, "Integration sequence:\\s+Hammersley")
  expect_manual_output_match(s1, "Integration points:\\s+567")
  expect_manual_output_match(s1, "Wald chi2\\(2\\)\\s*=\\s*99\\.32")
  expect_manual_output_match(s1, "Log simulated-likelihood\\s*=\\s*-295\\.04")
  expect_manual_row_approx(s1, "^\\s*premium\\s+", c(-2.672185, 0.269542, -9.91, 0.000, -3.200478, -2.143893), tol = 5e-3)
  expect_manual_row_approx(s1, "^\\s*deductible\\s+", c(-1.109975, 0.337406, -3.29, 0.001, -1.771278, -0.4486709), tol = 5e-3)
  expect_manual_row_approx(s1, "^\\s*sd\\(deducti~e\\)\\s+", c(0.8886822, 0.3641774, 0.3980416, 1.984104), tol = 1e-2)
  expect_manual_output_match(s1, "HCorp\\s+\\(base alternative\\)")
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(0.5208962, 0.2979741, 1.75, 0.080), tol = 5e-3)
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(-0.8426238, 0.2909169, -2.90, 0.004), tol = 5e-3)
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(-2.107124, 0.4436973, -4.75, 0.000), tol = 5e-3)
  expect_manual_row_approx(s1, "^\\s*_cons\\s+", c(-3.36121, 0.6795993, -4.95, 0.000), tol = 5e-3)
  expect_manual_output_match(s1, "LR test vs\\. fixed parameters: chibar2\\(01\\)\\s*=\\s*2\\.99")
  expect_equal(manual_tag(s1, "E_CMD"), "cmmixlogit")
  expect_equal(manual_num(s1, "E_N"), 1250)
  expect_equal(manual_num(s1, "E_N_CASE"), 250)
  expect_equal(manual_num(s1, "E_INTPTS"), 567)
  expect_manual_num_approx(s1, "E_LL", -295.04639, tol = 5e-2)
  expect_manual_num_approx(s1, "E_CHI2_C", 2.99, tol = 0.1)
  expect_manual_num_approx(s1, "E_P_C", 0.0420, tol = 0.01)

  s2 <- manual_section(res, "EX1_1000", "EX1_MARGINS")
  expect_equal(manual_num(s2, "E2_INTPTS"), 1000)
  expect_manual_num_approx(s2, "E2_LL", -295.04713, tol = 5e-2)
  expect_manual_row_approx(s2, "^\\s*premium\\s+", c(-2.672171, 0.2695616), tol = 5e-3)
  expect_manual_row_approx(s2, "^\\s*deductible\\s+", c(-1.109943, 0.337404), tol = 5e-3)
  expect_manual_row_approx(s2, "^\\s*sd\\(deducti~e\\)\\s+", c(0.8885033, 0.3643278), tol = 1e-2)

  sm <- manual_section(res, "EX1_MARGINS", "EX1_MARGINS_AT")
  expect_manual_row_approx(sm, "^\\s*Health\\s+", c(0.2039552, 0.0224378, 9.09, 0.000), tol = 2e-3)
  expect_manual_row_approx(sm, "^\\s*HCorp\\s+", c(0.2573735, 0.0240836, 10.69, 0.000), tol = 2e-3)
  expect_manual_row_approx(sm, "^\\s*SickInc\\s+", c(0.219662, 0.0223481, 9.83, 0.000), tol = 2e-3)
  expect_manual_row_approx(sm, "^\\s*MGroup\\s+", c(0.187416, 0.0218151, 8.59, 0.000), tol = 2e-3)
  expect_manual_row_approx(sm, "^\\s*MoonHealth\\s+", c(0.1315932, 0.0192139, 6.85, 0.000), tol = 2e-3)

  sma <- manual_section(res, "EX1_MARGINS_AT")
  expect_manual_output_match(sma, "Alternative:\\s+HCorp")
  expect_manual_row_approx(sma, "^\\s*Health\\s+", c(0.2287178, 0.0240772, 9.50, 0.000), tol = 2e-3)
  expect_manual_row_approx(sma, "^\\s*HCorp\\s+", c(0.1751858, 0.0188653, 9.29, 0.000), tol = 2e-3)
  expect_manual_row_approx(sma, "^\\s*SickInc\\s+", c(0.2439653, 0.0238211, 10.24, 0.000), tol = 2e-3)
  expect_manual_row_approx(sma, "^\\s*MGroup\\s+", c(0.2073507, 0.0233282, 8.89, 0.000), tol = 2e-3)
  expect_manual_row_approx(sma, "^\\s*MoonHealth\\s+", c(0.1447803, 0.020706, 6.99, 0.000), tol = 2e-3)
})

test_that("CM manual 004 cmmixlogit: example 2 correlated random coefficients", {
  res <- run_manual_example(
    c(
      'use "inschoice.dta", clear',
      "cmset id insurance",
      "cmmixlogit choice, random(deductible premium, correlated)"
    ),
    data = "inschoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Integration points:\\s+588")
  expect_manual_output_match(res, "Log simulated-likelihood\\s*=\\s*-294\\.0")
  expect_manual_row_approx(res, "^\\s*deductible\\s+", c(-1.323078, 0.4620074), tol = 0.03)
  expect_manual_row_approx(res, "^\\s*premium\\s+", c(-3.043368, 0.4667707), tol = 0.03)
  expect_manual_row_approx(res, "^\\s*sd\\(deducti~e\\)\\s+", c(1.250886, 0.6835422), tol = 0.08)
  expect_manual_row_approx(res, "^\\s*sd\\(premium\\)\\s+", c(1.066745, 0.6118013), tol = 0.08)
  expect_manual_row_approx(res, "^\\s*premium\\)\\s+", c(0.5492364, 0.5488277), tol = 0.08)
  expect_manual_output_match(res, "LR test vs\\. fixed parameters: chi2\\(3\\)\\s*=\\s*5\\.0")
})

test_that("CM manual 004 cmmixlogit: example 3 lognormal random coef and nlcom", {
  res <- run_manual_example(
    c(
      'use "inschoice.dta", clear',
      "cmset id insurance",
      "generate negpremium = -premium",
      'display "EX3_FIT"',
      "cmmixlogit choice, random(deductible) random(negpremium, lnormal) casevars(income)",
      "local m _b[insurance:negpremium]",
      "local s _b[/Lognormal:sd(negpremium)]",
      'display "EX3_NLCOM_MEAN"',
      "nlcom mean: -exp(`m'+`s'^2/2)",
      'display "EX3_NLCOM_SD"',
      "nlcom sd: sqrt(exp(2*`m'+`s'^2)*(exp(`s'^2)-1)), nopval"
    ),
    data = "inschoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sf <- manual_section(res, "EX3_FIT", "EX3_NLCOM_MEAN")
  expect_manual_output_match(sf, "Integration points:\\s+579")
  # Verified in R via 100k antithetic MC draws (LL=-288.854520) and 10k Halton (-288.854410):
  # Dodo's -288.8503 (LR 4.16) is within 0.004 of the exact integral; Stata's 579-draw Hammersley had +0.085 QMC noise.
  expect_manual_output_match(sf, "Log simulated-likelihood\\s*=\\s*-288\\.[78]")
  expect_manual_row_approx(sf, "^\\s*deductible\\s+", c(-1.141117, 0.3648257), tol = 0.02)
  expect_manual_row_approx(sf, "^\\s*negpremium\\s+", c(1.065557, 0.1175425), tol = 0.02)
  expect_manual_output_match(sf, "/Normal")
  expect_manual_row_approx(sf, "^\\s*sd\\(deducti~e\\)\\s+", c(0.7946425, 0.4502895), tol = 0.05)
  expect_manual_output_match(sf, "/Lognormal")
  expect_manual_row_approx(sf, "^\\s*sd\\(negprem~m\\)\\s+", c(0.3132935, 0.1398278), tol = 0.03)
  expect_manual_output_match(sf, "LR test vs\\. fixed parameters: chi2\\(2\\)\\s*=\\s*4\\.[123]")

  sm <- manual_section(res, "EX3_NLCOM_MEAN", "EX3_NLCOM_SD")
  expect_manual_row_approx(sm, "^\\s*mean\\s+", c(-3.048449, 0.4138273, -7.37, 0.000), tol = 0.05)

  ss <- manual_section(res, "EX3_NLCOM_SD")
  expect_manual_row_approx(ss, "^\\s*sd\\s+", c(0.978981, 0.5431803), tol = 0.08)
  expect_false(any(grepl("P>\\|z\\|", ss$lines)), info = "nopval should suppress P>|z| column")
})

test_that("CM manual 004 cmmixlogit: example 4 random intercepts", {
  res <- run_manual_example(
    c(
      'use "inschoice.dta", clear',
      "cmset id insurance",
      "cmmixlogit choice deductible premium, casevars(income) random(i.insurance, correlated) noconstant intpoints(1000)"
    ),
    data = "inschoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Integration points:\\s+1000")
  expect_manual_output_match(res, "Log simulated-likelihood\\s*=\\s*-287\\.")
  expect_manual_row_approx(res, "^\\s*deductible\\s+", c(-1.27205, 0.4228305), tol = 0.05)
  expect_manual_row_approx(res, "^\\s*premium\\s+", c(-3.385171, 0.5534678), tol = 0.08)
  expect_manual_output_match(res, "HCorp\\s+\\(base alternative\\)")
  expect_manual_output_match(res, "LR test vs\\. fixed parameters: chi2\\(10\\)")
})
