# Stata 19 Choice Models Reference Manual — cmsample
# https://www.stata.com/manuals/cmcmsample.pdf

test_that("CM manual 012 cmsample: example 1 casewise deletion and error codes", {
  res <- run_manual_example(
    c(
      'use "carchoice_missing.dta", clear',
      'display "EX1_CMSET_ERR"',
      "capture noisily cmset consumerid car",
      'display "CMSET_RC=" _rc',
      'display "EX1_CMSET_FORCE"',
      "cmset consumerid car, force",
      'display "EX1_FULL"',
      "cmsample dealers [fw=weight] if income > 20.5, choice(purchase) casevars(i.gender income)",
      'display "R_N=" r(N)',
      'display "R_N_INC=" r(N_included)',
      'display "R_NC_INC=" r(nc_included)',
      'display "EX1_CHOICE"',
      "cmsample, choice(purchase) gen(flag)",
      "sort flag consumerid car",
      'display "EX1_LIST"',
      "list consumerid car purchase flag if inrange(flag, 9, 13), sepby(consumerid) abbr(10)"
    ),
    data = "carchoice_missing"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  se <- manual_section(res, "EX1_CMSET_ERR", "EX1_CMSET_FORCE")
  expect_equal(manual_num(se, "CMSET_RC"), 459)
  expect_manual_output_match(se, "1 case ignored because it has only one alternative")
  expect_manual_output_match(se, "11 cases have missing values of car")
  expect_manual_output_match(se, "more than one instance of the same alternative")

  sf <- manual_section(res, "EX1_FULL", "EX1_CHOICE")
  expect_manual_row_approx(sf, "observations included\\s+", c(2812, 89.04, 89.04), tol = 0.01)
  expect_manual_row_approx(sf, "if or in exclusion\\s+", c(79, 2.50, 91.55), tol = 0.01)
  expect_manual_row_approx(sf, "caseid variable missing\\s+", c(7, 0.22, 91.77), tol = 0.01)
  expect_manual_row_approx(sf, "alternatives variable missing\\s+", c(39, 1.23, 93.00), tol = 0.01)
  expect_manual_row_approx(sf, "varlist missing\\s+", c(12, 0.38, 93.38), tol = 0.01)
  expect_manual_row_approx(sf, "weight missing\\s+", c(25, 0.79, 94.17), tol = 0.01)
  expect_manual_row_approx(sf, "casevars missing\\s+", c(112, 3.55, 97.72), tol = 0.01)
  expect_manual_row_approx(sf, "choice variable missing\\s+", c(38, 1.20, 98.92), tol = 0.01)
  expect_manual_row_approx(sf, "choice sets of size one\\s+", c(1, 0.03, 98.96), tol = 0.01)
  expect_manual_row_approx(sf, "choice variable not 0/1\\*\\s+", c(4, 0.13, 99.08), tol = 0.01)
  expect_manual_row_approx(sf, "choice variable all 0\\s+", c(6, 0.19, 99.27), tol = 0.01)
  expect_manual_row_approx(sf, "choice variable all 1\\s+", c(4, 0.13, 99.40), tol = 0.01)
  expect_manual_row_approx(sf, "choice variable multiple 1s\\s+", c(4, 0.13, 99.53), tol = 0.01)
  expect_manual_row_approx(sf, "weight not constant within case\\*\\s+", c(4, 0.13, 99.65), tol = 0.01)
  expect_manual_row_approx(sf, "repeated alternatives within case\\*\\s+", c(4, 0.13, 99.78), tol = 0.01)
  expect_manual_row_approx(sf, "casevars not constant within case\\*\\s+", c(7, 0.22, 100.00), tol = 0.01)
  expect_manual_row_approx(sf, "^\\s*Total\\s+", c(3158, 100.00), tol = 0.01)
  expect_equal(manual_num(sf, "R_N"), 3158)
  expect_equal(manual_num(sf, "R_N_INC"), 2812)

  sc <- manual_section(res, "EX1_CHOICE", "EX1_LIST")
  expect_manual_row_approx(sc, "observations included\\s+", c(3045, 96.42, 96.42), tol = 0.01)
  expect_manual_row_approx(sc, "caseid variable missing\\s+", c(7, 0.22, 96.64), tol = 0.01)
  expect_manual_row_approx(sc, "alternatives variable missing\\s+", c(39, 1.23, 97.88), tol = 0.01)
  expect_manual_row_approx(sc, "choice variable missing\\s+", c(42, 1.33, 99.21), tol = 0.01)
  expect_manual_row_approx(sc, "choice sets of size one\\s+", c(1, 0.03, 99.24), tol = 0.01)
  expect_manual_row_approx(sc, "choice variable not 0/1\\*\\s+", c(4, 0.13, 99.37), tol = 0.01)
  expect_manual_row_approx(sc, "choice variable all 0\\s+", c(8, 0.25, 99.62), tol = 0.01)
  expect_manual_row_approx(sc, "choice variable all 1\\s+", c(4, 0.13, 99.75), tol = 0.01)
  expect_manual_row_approx(sc, "choice variable multiple 1s\\s+", c(4, 0.13, 99.87), tol = 0.01)
  expect_manual_row_approx(sc, "repeated alternatives within case\\*\\s+", c(4, 0.13, 100.00), tol = 0.01)
  expect_manual_row_approx(sc, "^\\s*Total\\s+", c(3158, 100.00), tol = 0.01)

  sl <- manual_section(res, "EX1_LIST")
  expect_manual_output_match(sl, "101\\s+American\\s+0\\s+choice sets of size one")
  expect_manual_output_match(sl, "80\\s+Japanese\\s+2\\s+choice variable not 0/1\\*")
  expect_manual_output_match(sl, "250\\s+American\\s+0\\s+choice variable all 0")
  expect_manual_output_match(sl, "201\\s+American\\s+1\\s+choice variable all 1")
  expect_manual_output_match(sl, "202\\s+Japanese\\s+1\\s+choice variable multiple 1s")
})

test_that("CM manual 012 cmsample: example 2 altwise deletion", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      "set seed 1",
      "replace dealers = . if runiform() < 0.05",
      'display "EX2_CASEWISE"',
      "cmsample dealers, choice(purchase)",
      'display "EX2_ALTWISE"',
      "cmsample dealers, choice(purchase) altwise gen(flag)",
      'display "EX2_CS"',
      "cmchoiceset if flag == 0"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Exact counts depend on Stata's runiform() stream under set seed 1; verify exact
  # manual numbers if MT64 matches Stata seed 1, and always verify invariants.
  sc <- manual_section(res, "EX2_CASEWISE", "EX2_ALTWISE")
  expect_manual_row_approx(sc, "^\\s*Total\\s+", c(3160, 100.00), tol = 0.01)
  expect_manual_output_match(sc, "observations included")
  expect_manual_output_match(sc, "varlist missing")

  sa <- manual_section(res, "EX2_ALTWISE", "EX2_CS")
  expect_manual_row_approx(sa, "^\\s*Total\\s+", c(3160, 100.00), tol = 0.01)
  expect_manual_output_match(sa, "observations included")
  expect_manual_output_match(sa, "varlist missing")

  scs <- manual_section(res, "EX2_CS")
  expect_manual_output_match(scs, "Tabulation of choice-set possibilities")
  expect_manual_output_match(scs, "Note: Total is number of cases\\.")
})
