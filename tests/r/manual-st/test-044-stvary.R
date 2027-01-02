# Stata 19 Survival Analysis Reference Manual — stvary
# https://www.stata.com/manuals/ststvary.pdf
#
# Worked examples:
# - Reporting time-varying covariates on Stanford heart transplant data (stan3.dta)
# - Reporting errors and missingness for sex and drug (stvaryex.dta)

test_that("ST manual 044 stvary: stan3.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'display "VARY_BEGIN"',
      'stvary',
      'display "CONS=" r(cons)',
      'display "VARIES=" r(varies)',
      'display "NEVER=" r(never)',
      'display "ALWAYS=" r(always)',
      'display "MISS=" r(miss)'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "VARY_BEGIN")
  expect_manual_output_match(sec, "Failure _d:\\s+died")
  expect_manual_output_match(sec, "Analysis time _t:\\s+t1")
  expect_manual_output_match(sec, "ID variable:\\s+id")
  expect_manual_row_approx(sec, "^\\s*year\\s+", c(103, 0, 103, 0, 0), tol = 0, label = "year")
  expect_manual_row_approx(sec, "^\\s*age\\s+", c(103, 0, 103, 0, 0), tol = 0, label = "age")
  expect_manual_row_approx(sec, "^\\s*stime\\s+", c(103, 0, 103, 0, 0), tol = 0, label = "stime")
  expect_manual_row_approx(sec, "^\\s*surgery\\s+", c(103, 0, 103, 0, 0), tol = 0, label = "surgery")
  expect_manual_row_approx(sec, "^\\s*transplant\\s+", c(103, 0, 103, 0, 0), tol = 0, label = "transplant")
  expect_manual_row_approx(sec, "^\\s*wait\\s+", c(103, 0, 103, 0, 0), tol = 0, label = "wait")
  expect_manual_row_approx(sec, "^\\s*posttran\\s+", c(34, 69, 103, 0, 0), tol = 0, label = "posttran")

  # r() reflects the last variable (posttran)
  expect_manual_num_approx(sec, "CONS", 34, tol = 0)
  expect_manual_num_approx(sec, "VARIES", 69, tol = 0)
  expect_manual_num_approx(sec, "NEVER", 103, tol = 0)
  expect_manual_num_approx(sec, "ALWAYS", 0, tol = 0)
  expect_manual_num_approx(sec, "MISS", 0, tol = 0)
})

test_that("ST manual 044 stvary: stvaryex.dta sex and drug match manual", {
  res <- run_manual_example(
    c(
      'use "stvaryex.dta", clear',
      'display "VARY_BEGIN"',
      'stvary sex drug',
      'display "CONS=" r(cons)',
      'display "VARIES=" r(varies)',
      'display "NEVER=" r(never)',
      'display "ALWAYS=" r(always)',
      'display "MISS=" r(miss)'
    ),
    data = "stvaryex"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "VARY_BEGIN")
  expect_manual_output_match(sec, "Failure _d:\\s+fail")
  expect_manual_output_match(sec, "Analysis time _t:\\s+t")
  expect_manual_output_match(sec, "Exit on or before:\\s+time \\.")
  expect_manual_output_match(sec, "ID variable:\\s+id")
  expect_manual_row_approx(sec, "^\\s*sex\\s+", c(119, 1, 119, 3, 1), tol = 0, label = "sex")
  expect_manual_row_approx(sec, "^\\s*drug\\s+", c(121, 2, 123, 0, 0), tol = 0, label = "drug")

  # r() reflects the last variable (drug)
  expect_manual_num_approx(sec, "CONS", 121, tol = 0)
  expect_manual_num_approx(sec, "VARIES", 2, tol = 0)
  expect_manual_num_approx(sec, "NEVER", 123, tol = 0)
  expect_manual_num_approx(sec, "ALWAYS", 0, tol = 0)
  expect_manual_num_approx(sec, "MISS", 0, tol = 0)
})
