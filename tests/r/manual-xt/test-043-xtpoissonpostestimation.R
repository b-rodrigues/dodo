# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtpoisson postestimation
# https://www.stata.com/manuals/xtxtpoissonpostestimation.pdf
#
# Worked examples:
#   Example 1: Predicted number of events (nu0) and incidence rate (iru0) with no random effect (ships)

test_that("xtpoisson postestimation: manual example 1 nu0 and iru0 predictions", {
  res <- run_manual_example(
    c(
      'use "ships.dta", clear',
      "quietly xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exposure(service) irr",
      'display "EX1_NU0"',
      "predict n_acc, nu0",
      "summarize n_acc",
      'display "EX1_NU0_N=" r(N)',
      'display "EX1_NU0_MEAN=" r(mean)',
      'display "EX1_NU0_SD=" r(sd)',
      'display "EX1_NU0_MIN=" r(min)',
      'display "EX1_NU0_MAX=" r(max)',
      'display "EX1_IRU0"',
      "predict acc_rate, iru0",
      "summarize acc_rate",
      'display "EX1_IRU0_N=" r(N)',
      'display "EX1_IRU0_MEAN=" r(mean)',
      'display "EX1_IRU0_SD=" r(sd)',
      'display "EX1_IRU0_MIN=" r(min)',
      'display "EX1_IRU0_MAX=" r(max)',
      'display "EX1_END"'
    ),
    data = "ships"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_nu0 <- manual_section(res, "EX1_NU0", "EX1_IRU0")
  expect_manual_output_match(sec_nu0, "\\(6 missing values generated\\)")
  expect_manual_row_approx(
    sec_nu0, "^\\s*n_acc\\s*(?:[|│]\\s*)?",
    c(34, 13.52307, 23.15885, 0.0617592, 83.31905),
    tol = 1e-3
  )
  expect_manual_num_approx(sec_nu0, "EX1_NU0_N", 34, tol = 1e-6)
  expect_manual_num_approx(sec_nu0, "EX1_NU0_MEAN", 13.52307, tol = 1e-4)
  expect_manual_num_approx(sec_nu0, "EX1_NU0_SD", 23.15885, tol = 1e-4)
  expect_manual_num_approx(sec_nu0, "EX1_NU0_MIN", 0.0617592, tol = 1e-4)
  expect_manual_num_approx(sec_nu0, "EX1_NU0_MAX", 83.31905, tol = 1e-3)

  sec_ir <- manual_section(res, "EX1_IRU0", "EX1_END")
  expect_manual_row_approx(
    sec_ir, "^\\s*acc_rate\\s*(?:[|│]\\s*)?",
    c(40, 0.002975, 0.0010497, 0.0013724, 0.0047429),
    tol = 1e-4
  )
  expect_manual_num_approx(sec_ir, "EX1_IRU0_N", 40, tol = 1e-6)
  expect_manual_num_approx(sec_ir, "EX1_IRU0_MEAN", 0.002975, tol = 1e-4)
  expect_manual_num_approx(sec_ir, "EX1_IRU0_SD", 0.0010497, tol = 1e-4)
  expect_manual_num_approx(sec_ir, "EX1_IRU0_MIN", 0.0013724, tol = 1e-4)
  expect_manual_num_approx(sec_ir, "EX1_IRU0_MAX", 0.0047429, tol = 1e-4)
})
