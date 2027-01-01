# Stata 19 Multiple-Imputation Reference Manual — mi add
# https://www.stata.com/manuals/mimiadd.pdf

test_that("mi add combines imputations from using dataset holding m=0 constant", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id x y",
      "1 1 10",
      "2 2 .",
      "3 3 30",
      "end",
      "mi set wide",
      "mi register imputed y",
      "mi set M = 2",
      "replace _1_y = 21 in 2",
      "replace _2_y = 22 in 2",
      'save "master.dta", replace',
      "replace _1_y = 23 in 2",
      "replace _2_y = 24 in 2",
      'save "other.dta", replace',
      'use "master.dta", clear',
      'mi add id using "other.dta", assert(match)',
      'display "ADD_M=" r(m)',
      'display "ADD_UM=" r(unmatched_m)',
      'display "ADD_UU=" r(unmatched_u)',
      'display "ADD_IF=" r(imputed_f)',
      'save "added.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ADD_M"), 2)
  expect_equal(manual_num(res, "ADD_UM"), 0)
  expect_equal(manual_num(res, "ADD_UU"), 0)
  expect_identical(manual_tag(res, "ADD_IF"), "y")

  out <- haven::read_dta(file.path(res$workdir, "added.dta"))
  expect_equal(as.numeric(out$`_1_y`), c(10, 21, 30), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_y`), c(10, 22, 30), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_3_y`), c(10, 23, 30), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_4_y`), c(10, 24, 30), tolerance = 1e-6)
})
