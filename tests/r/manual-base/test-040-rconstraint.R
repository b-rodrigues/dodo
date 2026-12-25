# Stata 19 Base Reference Manual — constraint
# https://www.stata.com/manuals/rconstraint.pdf
#
# Example 1 uses sysdsn1 (health insurance data) to define, list, and drop
# numbered constraints, including constraints with equation names and
# interaction syntax, then clears them with constraint drop _all.

test_that("constraint: manual example 1 define, list, and drop constraints", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "constraint 2 [indemnity]2.site = 0",
      "constraint list",
      "constraint drop 2",
      "constraint get 2",
      'display "C2_AFTER_DROP=" r(defined)',
      "constraint list",
      "constraint 1 [Indemnity]",
      "constraint 10 [Indemnity]: 1.site 2.site",
      "constraint 11 [Indemnity]: 3.site",
      "constraint 21 [Prepaid=Uninsure]: nonwhite",
      "constraint 30 [Prepaid]",
      "constraint 31 [Insure]",
      "constraint list",
      "constraint drop 21-25, 31",
      "constraint get 21",
      'display "C21_AFTER_DROP=" r(defined)',
      "constraint get 31",
      'display "C31_AFTER_DROP=" r(defined)',
      "constraint get 30",
      'display "C30_KEPT=" r(defined)',
      "constraint list",
      "constraint drop _all",
      "constraint get 1",
      'display "C1_AFTER_ALL=" r(defined)',
      "constraint get 30",
      'display "C30_AFTER_ALL=" r(defined)',
      "constraint list"
    ),
    data = "sysdsn1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "2:\\s+\\[indemnity\\]2\\.site = 0")
  expect_manual_output_match(res, "1:\\s+\\[Indemnity\\]")
  expect_manual_output_match(res, "10:\\s+\\[Indemnity\\]: 1\\.site 2\\.site")
  expect_manual_output_match(res, "11:\\s+\\[Indemnity\\]: 3\\.site")
  expect_manual_output_match(res, "21:\\s+\\[Prepaid=Uninsure\\]: nonwhite")
  expect_manual_output_match(res, "30:\\s+\\[Prepaid\\]")
  expect_manual_output_match(res, "31:\\s+\\[Insure\\]")

  expect_equal(manual_num(res, "C2_AFTER_DROP"), 0)
  expect_equal(manual_num(res, "C21_AFTER_DROP"), 0)
  expect_equal(manual_num(res, "C31_AFTER_DROP"), 0)
  expect_equal(manual_num(res, "C30_KEPT"), 1)
  expect_equal(manual_num(res, "C1_AFTER_ALL"), 0)
  expect_equal(manual_num(res, "C30_AFTER_ALL"), 0)
})
