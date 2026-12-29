# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtprobit postestimation
# https://www.stata.com/manuals/xtxtprobitpostestimation.pdf
#
# Worked examples:
#   Example 1: Calculating average marginal effects after xtprobit, pa (union)

test_that("xtprobit postestimation: manual example 1 average marginal effects", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "quietly xtprobit union age grade i.not_smsa south##c.year, pa",
      'display "EX1_MARGINS"',
      "margins, dydx(*)",
      'display "EX1_N=" r(N)',
      'display "EX1_END"'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX1_MARGINS", "EX1_END")
  expect_manual_output_match(sec, "Average marginal effects")
  expect_manual_row_approx(sec, "Number of obs\\s*=\\s*", 26200, tol = 1e-6)
  expect_manual_output_match(sec, "Model VCE:\\s*Conventional")
  expect_manual_output_match(sec, "Expression:\\s*Pr\\(union != 0\\),\\s*predict\\(\\)")
  expect_manual_output_match(sec, "dy/dx wrt:\\s*age grade 1\\.not_smsa 1\\.south year")
  expect_manual_output_match(sec, "Delta-method")
  expect_manual_row_approx(
    sec, "^\\s*age\\s*(?:[|│]\\s*)?",
    c(0.0025337, 0.0015035, 1.69, 0.092, -0.0004132, 0.0054805),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*grade\\s*(?:[|│]\\s*)?",
    c(0.0094109, 0.0017566, 5.36, 0.000, 0.005968, 0.0128537),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*1\\.not_smsa\\s*(?:[|│]\\s*)?",
    c(-0.0199744, 0.0075879, -2.63, 0.008, -0.0348464, -0.0051023),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*1\\.south\\s*(?:[|│]\\s*)?",
    c(-0.0910805, 0.0073315, -12.42, 0.000, -0.10545, -0.076711),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*year\\s*(?:[|│]\\s*)?",
    c(-0.000938, 0.0015413, -0.61, 0.543, -0.0039589, 0.0020828),
    tol = 1e-3
  )
  expect_manual_output_match(sec, "dy/dx for factor levels is the discrete change from the base level\\.")
  expect_manual_num_approx(sec, "EX1_N", 26200, tol = 1e-6)
})
