# Stata 19 Choice Models Reference Manual — cmchoiceset
# https://www.stata.com/manuals/cmcmchoiceset.pdf

test_that("CM manual 001 cmchoiceset: example 1 one-way tables", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      'display "EX1_DEFAULT"',
      "cmchoiceset",
      'display "R_N=" r(N)',
      'display "R_R=" r(r)',
      'display "R_C=" r(c)',
      "describe car",
      "label list nation",
      'display "EX1_OBS"',
      "cmchoiceset, observations",
      'display "R_OBS_N=" r(N)',
      'display "R_OBS_R=" r(r)'
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_DEFAULT", "EX1_OBS")
  expect_manual_output_match(ex1, "Tabulation of choice-set possibilities")
  expect_manual_row_approx(ex1, "^\\s*1 2 3\\s+", c(380, 42.94, 42.94), tol = 0.01)
  expect_manual_row_approx(ex1, "^\\s*1 2 3 4\\s+", c(505, 57.06, 100.00), tol = 0.01)
  expect_manual_row_approx(ex1, "^\\s*Total\\s+", c(885, 100.00), tol = 0.01)
  expect_manual_output_match(ex1, "Note: Total is number of cases\\.")
  expect_equal(manual_num(ex1, "R_N"), 885)
  expect_equal(manual_num(ex1, "R_R"), 2)
  expect_equal(manual_num(ex1, "R_C"), 1)
  expect_manual_output_match(ex1, "1\\s+American")
  expect_manual_output_match(ex1, "2\\s+Japanese")
  expect_manual_output_match(ex1, "3\\s+European")
  expect_manual_output_match(ex1, "4\\s+Korean")

  ex1_obs <- manual_section(res, "EX1_OBS")
  expect_manual_row_approx(ex1_obs, "^\\s*1 2 3\\s+", c(1140, 36.08, 36.08), tol = 0.01)
  expect_manual_row_approx(ex1_obs, "^\\s*1 2 3 4\\s+", c(2020, 63.92, 100.00), tol = 0.01)
  expect_manual_row_approx(ex1_obs, "^\\s*Total\\s+", c(3160, 100.00), tol = 0.01)
  expect_manual_output_match(ex1_obs, "Note: Total is number of observations\\.")
  expect_equal(manual_num(ex1_obs, "R_OBS_N"), 3160)
  expect_equal(manual_num(ex1_obs, "R_OBS_R"), 2)
})

test_that("CM manual 001 cmchoiceset: example 2 two-way tables, error r(459), altwise, transpose", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      'display "EX2_GENDER"',
      "cmchoiceset gender",
      'display "EX2_MISS_OBS"',
      "cmchoiceset gender, missing observations",
      'display "EX2_MISS_ERR"',
      "capture noisily cmchoiceset gender, missing",
      'display "MISS_ERR_RC=" _rc',
      'display "EX2_ALTWISE"',
      "cmchoiceset gender, altwise",
      'display "EX2_CLOGIT_ALTWISE"',
      "quietly cmclogit purchase, casevar(i.gender) altwise",
      "cmchoiceset if e(sample) == 1",
      'display "EX2_TRANSPOSE"',
      "cmchoiceset dealers, observations missing transpose"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX2_GENDER", "EX2_MISS_OBS")
  expect_manual_output_match(s1, "Tabulation of choice-set possibilities by gender")
  expect_manual_row_approx(s1, "^\\s*1 2 3\\s+", c(102, 271, 373), tol = 0)
  expect_manual_row_approx(s1, "^\\s*1 2 3 4\\s+", c(134, 355, 489), tol = 0)
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(236, 626, 862), tol = 0)
  expect_manual_output_match(s1, "Note: Total is number of cases\\.")

  s2 <- manual_section(res, "EX2_MISS_OBS", "EX2_MISS_ERR")
  expect_manual_row_approx(s2, "^\\s*1 2 3\\s+", c(306, 827, 7, 1140), tol = 0)
  expect_manual_row_approx(s2, "^\\s*1 2 3 4\\s+", c(548, 1456, 16, 2020), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(854, 2283, 23, 3160), tol = 0)
  expect_manual_output_match(s2, "Note: Total is number of observations\\.")

  s_err <- manual_section(res, "EX2_MISS_ERR", "EX2_ALTWISE")
  expect_equal(manual_num(s_err, "MISS_ERR_RC"), 459)
  expect_manual_output_match(s_err, "casevar not constant within case")
  expect_manual_output_match(s_err, "23 cases \\(85 obs\\)")

  s3 <- manual_section(res, "EX2_ALTWISE", "EX2_CLOGIT_ALTWISE")
  expect_manual_row_approx(s3, "^\\s*1 2\\s+", c(0, 2, 2), tol = 0)
  expect_manual_row_approx(s3, "^\\s*1 2 3\\s+", c(104, 274, 378), tol = 0)
  expect_manual_row_approx(s3, "^\\s*1 2 3 4\\s+", c(134, 355, 489), tol = 0)
  expect_manual_row_approx(s3, "^\\s*1 2 4\\s+", c(0, 4, 4), tol = 0)
  expect_manual_row_approx(s3, "^\\s*1 3\\s+", c(0, 2, 2), tol = 0)
  expect_manual_row_approx(s3, "^\\s*1 3 4\\s+", c(1, 1, 2), tol = 0)
  expect_manual_row_approx(s3, "^\\s*2 3\\s+", c(0, 3, 3), tol = 0)
  expect_manual_row_approx(s3, "^\\s*2 3 4\\s+", c(1, 4, 5), tol = 0)
  expect_manual_row_approx(s3, "^\\s*Total\\s+", c(240, 645, 885), tol = 0)

  s4 <- manual_section(res, "EX2_CLOGIT_ALTWISE", "EX2_TRANSPOSE")
  expect_manual_row_approx(s4, "^\\s*1 2\\s+", c(2, 0.23, 0.23), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*1 2 3\\s+", c(378, 42.71, 42.94), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*1 2 3 4\\s+", c(489, 55.25, 98.19), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*1 2 4\\s+", c(4, 0.45, 98.64), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*1 3\\s+", c(2, 0.23, 98.87), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*1 3 4\\s+", c(2, 0.23, 99.10), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*2 3\\s+", c(3, 0.34, 99.44), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*2 3 4\\s+", c(5, 0.56, 100.00), tol = 0.01)
  expect_manual_row_approx(s4, "^\\s*Total\\s+", c(885, 100.00), tol = 0.01)

  s5 <- manual_section(res, "EX2_TRANSPOSE")
  expect_manual_output_match(s5, "Tabulation of dealers by choice-set possibilities")
  expect_manual_row_approx(s5, "^\\s*0\\s+", c(0, 2, 2), tol = 0)
  expect_manual_row_approx(s5, "^\\s*1\\s+", c(28, 372, 400), tol = 0)
  expect_manual_row_approx(s5, "^\\s*13\\s+", c(6, 8, 14), tol = 0)
  expect_manual_row_approx(s5, "^\\s*Total\\s+", c(1140, 2020, 3160), tol = 0)
})

test_that("CM manual 001 cmchoiceset: example 3 generate() and margins over(choiceset)", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      "quietly cmclogit purchase dealers, casevar(i.gender income)",
      'display "EX3_GEN"',
      "cmchoiceset if e(sample) == 1, generate(choiceset)",
      "describe choiceset",
      "label list choiceset",
      'display "EX3_MARGINS"',
      "margins, over(choiceset)"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sg <- manual_section(res, "EX3_GEN", "EX3_MARGINS")
  expect_manual_row_approx(sg, "^\\s*1 2 3\\s+", c(373, 43.27, 43.27), tol = 0.01)
  expect_manual_row_approx(sg, "^\\s*1 2 3 4\\s+", c(489, 56.73, 100.00), tol = 0.01)
  expect_manual_row_approx(sg, "^\\s*Total\\s+", c(862, 100.00), tol = 0.01)
  expect_manual_output_match(sg, "choiceset\\s+byte\\s+%8\\.0g\\s+choiceset")
  expect_manual_output_match(sg, "1\\s+1 2 3")
  expect_manual_output_match(sg, "2\\s+1 2 3 4")

  sm <- manual_section(res, "EX3_MARGINS")
  expect_manual_output_match(sm, "Number of obs\\s*=\\s*3,075")
  expect_manual_row_approx(sm, "American\\s*#\\s*1 2 3\\b\\s*", c(0.4610168, 0.0172363, 26.75, 0.000, 0.4272343, 0.4947992), tol = 1e-4)
  expect_manual_row_approx(sm, "American\\s*#\\s*1 2 3 4\\b\\s*", c(0.4172612, 0.0169068, 24.68, 0.000, 0.3841246, 0.4503979), tol = 1e-4)
  expect_manual_row_approx(sm, "Japanese\\s*#\\s*1 2 3\\b\\s*", c(0.3840219, 0.0168052, 22.85, 0.000, 0.3510843, 0.4169596), tol = 1e-4)
  expect_manual_row_approx(sm, "Japanese\\s*#\\s*1 2 3 4\\b\\s*", c(0.3532921, 0.0161223, 21.91, 0.000, 0.3216929, 0.3848913), tol = 1e-4)
  expect_manual_row_approx(sm, "European\\s*#\\s*1 2 3\\b\\s*", c(0.1549613, 0.0123628, 12.53, 0.000, 0.1307307, 0.1791919), tol = 1e-4)
  expect_manual_row_approx(sm, "European\\s*#\\s*1 2 3 4\\b\\s*", c(0.1476471, 0.0117985, 12.51, 0.000, 0.1245225, 0.1707718), tol = 1e-4)
  expect_manual_output_match(sm, "Korean\\s*#\\s*1 2 3\\b.*not estimable")
  expect_manual_row_approx(sm, "Korean\\s*#\\s*1 2 3 4\\b\\s*", c(0.0817996, 0.0122163, 6.70, 0.000, 0.0578562, 0.105743), tol = 1e-4)
})

test_that("CM manual 001 cmchoiceset: example 4 panel choice data with time option", {
  res <- run_manual_example(
    c(
      'use "transport_unbalanced.dta", clear',
      "cmset id t alt",
      'display "EX4_TIME"',
      "cmchoiceset, time"
    ),
    data = "transport_unbalanced"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Panel data: Panels id and time t")
  expect_manual_output_match(res, "Panel by alternatives variable: _panelaltid \\(unbalanced\\)")
  expect_manual_output_match(res, "Time variable: t, 1 to 3, but with gaps")

  st <- manual_section(res, "EX4_TIME")
  expect_manual_output_match(st, "Tabulation of choice-set possibilities by time t")
  expect_manual_row_approx(st, "^\\s*1 2\\s+", c(0, 1, 0, 1), tol = 0)
  expect_manual_row_approx(st, "^\\s*1 2 3\\s+", c(5, 3, 0, 8), tol = 0)
  expect_manual_row_approx(st, "^\\s*1 2 3 4\\s+", c(483, 482, 500, 1465), tol = 0)
  expect_manual_row_approx(st, "^\\s*1 2 4\\s+", c(6, 3, 0, 9), tol = 0)
  expect_manual_row_approx(st, "^\\s*1 3 4\\s+", c(2, 3, 0, 5), tol = 0)
  expect_manual_row_approx(st, "^\\s*2 3 4\\s+", c(4, 8, 0, 12), tol = 0)
  expect_manual_row_approx(st, "^\\s*Total\\s+", c(500, 500, 500, 1500), tol = 0)
  expect_manual_output_match(st, "Note: Total is number of cases\\.")
})
