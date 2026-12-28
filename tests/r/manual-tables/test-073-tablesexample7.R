# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 7
# https://www.stata.com/manuals/tablesexample7.pdf
#
# Example 7: Table of regression results using survey data.
# Uses nhanes2l with svyset, svy: regress, collect layout, and styling.

test_that("tablesexample7: survey regression coefficients and design counts", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "svyset",
      "collect create ex7",
      "quietly: collect: svy: regress bpsystol bmi i.agegrp i.sex i.race",
      "collect layout (colname#result[_r_b] result[N_strata N_psu]) (cmdset)",
      'collect label levels cmdset 1 "Model for systolic BP"',
      "collect style header result[_r_b], level(hide)",
      "collect style showbase off",
      "collect style row stack, nobinder spacer",
      "collect style cell colname#result, nformat(%5.2f)",
      "collect style cell border_block, border(right, pattern(nil))",
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Sampling weights:\\s+finalwgt")
  expect_manual_output_match(res, "VCE:\\s+linearized")
  expect_manual_output_match(res, "Strata 1:\\s+strata")
  expect_manual_output_match(res, "Sampling unit 1:\\s+psu")

  expect_manual_output_match(res, "Rows: colname#result\\[_r_b\\] result\\[N_strata N_psu\\]")
  expect_manual_output_match(res, "Columns: cmdset")
  expect_manual_output_match(res, "Table 1: 28 x 1")

  expect_manual_output_match(res, "Body mass index \\(BMI\\)")
  expect_manual_output_match(res, "Coefficient\\s+1\\.314165")
  expect_manual_output_match(res, "Coefficient\\s+\\.9554468")
  expect_manual_output_match(res, "Coefficient\\s+6\\.40242")
  expect_manual_output_match(res, "Coefficient\\s+14\\.87049")
  expect_manual_output_match(res, "Coefficient\\s+21\\.61949")
  expect_manual_output_match(res, "Coefficient\\s+27\\.90405")
  expect_manual_output_match(res, "Coefficient\\s+-5\\.616304")
  expect_manual_output_match(res, "Coefficient\\s+1\\.397293")
  expect_manual_output_match(res, "Coefficient\\s+-\\.3119783")
  expect_manual_output_match(res, "Coefficient\\s+88\\.59293")
  expect_manual_output_match(res, "Number of strata\\s+31")
  expect_manual_output_match(res, "Number of sampled PSU\\s+62")

  expect_manual_output_match(res, "Model for systolic BP")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+1\\.31")
  expect_manual_output_match(res, "Age group")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+0\\.96")
  expect_manual_output_match(res, "40[-–]\\s*49\\s+6\\.40")
  expect_manual_output_match(res, "50[-–]\\s*59\\s+14\\.87")
  expect_manual_output_match(res, "60[-–]\\s*69\\s+21\\.62")
  expect_manual_output_match(res, "70\\+\\s+27\\.90")
  expect_manual_output_match(res, "Sex")
  expect_manual_output_match(res, "Female\\s+-5\\.62")
  expect_manual_output_match(res, "Race")
  expect_manual_output_match(res, "Black\\s+1\\.40")
  expect_manual_output_match(res, "Other\\s+-0\\.31")
  expect_manual_output_match(res, "Intercept\\s+88\\.59")
  expect_manual_output_match(res, "Number of strata\\s+31")
  expect_manual_output_match(res, "Number of sampled PSU\\s+62")
})

test_that("tablesexample7: R oracle reproduces survey-weighted coefficients and design sizes", {
  d <- manual_read_df("nhanes2l")
  fit <- stats::lm(
    bpsystol ~ bmi + factor(agegrp) + factor(sex) + factor(race),
    data = d,
    weights = finalwgt
  )
  expected <- c(
    88.5929346,
    1.3141653,
    0.9554468,
    6.4024202,
    14.8704938,
    21.6194859,
    27.9040472,
    -5.6163037,
    1.3972935,
    -0.3119783
  )
  expect_equal(unname(stats::coef(fit)), expected, tolerance = 1e-6)
  expect_length(unique(d$strata), 31L)
  expect_length(unique(paste(d$strata, d$psu)), 62L)
})
