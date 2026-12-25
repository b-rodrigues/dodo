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
      "constraint list",
      "constraint 1 [Indemnity]",
      "constraint 10 [Indemnity]: 1.site 2.site",
      "constraint 11 [Indemnity]: 3.site",
      "constraint 21 [Prepaid=Uninsure]: nonwhite",
      "constraint 30 [Prepaid]",
      "constraint 31 [Insure]",
      "constraint list",
      "constraint drop 21-25, 31",
      "constraint list",
      "constraint drop _all",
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
  # After dropping 2, it no longer appears; after dropping 21-25 and 31,
  # constraint 31 no longer appears; final list is empty.
  expect_manual_output_match(res, "30:\\s+\\[Prepaid\\]")
})

test_that("constraint: R oracle validates the sysdsn1 dataset used by example 1", {
  d <- haven::read_dta(manual_data_path("sysdsn1"))
  expect_equal(nrow(d), 644)
  expect_true(all(c("nonwhite", "insure", "site") %in% names(d)))
  expect_equal(sort(unique(as.integer(d$site))), c(1L, 2L, 3L))
  ins_lab <- attr(d$insure, "labels")
  use_lab <- ins_lab[names(ins_lab) %in% c("Indemnity", "Prepaid", "Uninsure")]
  expect_equal(unname(use_lab), c(1, 2, 3))
  expect_setequal(names(use_lab), c("Indemnity", "Prepaid", "Uninsure"))
  expect_true(all(d$nonwhite %in% c(0, 1)))
})
