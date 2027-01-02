# Stata 19 Survey Data Reference Manual — svydescribe
# https://www.stata.com/manuals/svysvydescribe.pdf
#
# Examples 1-2: nhanes2b svydescribe, missing SE on hdresult, single,
# finalstage, stratum collapse, and if e(sample), single; plus stage(2) and
# generate(newvar).

test_that("svydescribe manual 021: examples 1-2 on nhanes2b and stage(2) on highschool", {
  res <- run_manual_example(
    c(
      'display "EX1A"',
      'use "nhanes2b.dta", clear',
      "svyset psuid [pweight=finalwgt], strata(stratid)",
      "svydescribe",
      'display "EX1B_MISS"',
      "svy: mean hdresult",
      'display "EX1C_SINGLE"',
      "svydescribe hdresult, single",
      'display "EX1D_FINAL"',
      "svydescribe hdresult, finalstage",
      'display "EX1E_COLLAPSE"',
      "generate newstr = stratid",
      "generate newpsu = psuid",
      "replace newpsu = psuid + 2 if stratid == 1",
      "replace newstr = 2 if stratid == 1",
      "svyset newpsu [pweight=finalwgt], strata(newstr)",
      "svydescribe hdresult, finalstage",
      'display "EX1F_MEAN"',
      "svy: mean hdresult",
      'display "EX2"',
      'use "nhanes2b.dta", clear',
      "svy: mean hdresult",
      "svydescribe if e(sample), single generate(onepsu)",
      "count if onepsu == 1",
      'display "ONEPSU_N=" r(N)',
      'display "STAGE2"',
      'use "highschool.dta", clear',
      "svydescribe, stage(2)"
    ),
    data = c("nhanes2b", "highschool")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1a <- manual_section(res, "EX1A", "EX1B_MISS")
  expect_manual_row_approx(e1a, "^\\s*1\\s+", c(2, 380, 165, 190.0, 215), tol = 0.05)
  expect_manual_row_approx(e1a, "^\\s*31\\s+62\\s+", c(10351, 67, 167.0, 288), tol = 0.1)

  e1b <- manual_section(res, "EX1B_MISS", "EX1C_SINGLE")
  expect_manual_output_match(e1b, "Missing standard error because of stratum with single")
  expect_manual_output_match(e1b, "49\\.67141")

  e1c <- manual_section(res, "EX1C_SINGLE", "EX1D_FINAL")
  expect_manual_output_match(e1c, "1\\*")
  expect_manual_row_approx(e1c, "^\\s*1\\s+1\\*\\s+", c(1, 114, 266, 114, 114.0, 114), tol = 0.05)
  expect_manual_row_approx(e1c, "^\\s*2\\s+1\\*\\s+", c(1, 98, 87, 98, 98.0, 98), tol = 0.05)

  e1d <- manual_section(res, "EX1D_FINAL", "EX1E_COLLAPSE")
  expect_manual_output_match(e1d, "Describing final stage sampling units")
  expect_manual_row_approx(e1d, "^\\s*31\\s+62\\s+", c(8720, 1631), tol = 0)

  e1f <- manual_section(res, "EX1F_MEAN", "EX2")
  expect_manual_row_approx(e1f, "^\\s*hdresult\\s+", c(49.67141, 0.3830147, 48.88919, 50.45364), tol = 1e-3)

  e2 <- manual_section(res, "EX2", "STAGE2")
  expect_manual_row_approx(e2, "^\\s*1\\s+1\\*\\s+", c(114, 114, 114.0, 114), tol = 0.05)
  expect_manual_row_approx(e2, "^\\s*2\\s+1\\*\\s+", c(98, 98, 98.0, 98), tol = 0.05)
  expect_manual_num_approx(e2, "ONEPSU_N", 212, tol = 0)

  s2 <- manual_section(res, "STAGE2")
  expect_manual_output_match(s2, "Describing stage 2 sampling units")
})
