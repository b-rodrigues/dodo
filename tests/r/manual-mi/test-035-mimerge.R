# Stata 19 Multiple-Imputation Reference Manual — mi merge
# https://www.stata.com/manuals/mimimerge.pdf

test_that("mi merge merges mi data with non-mi and mi using datasets", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id nurseid y",
      "1 10 100",
      "2 20 .",
      "3 10 300",
      "end",
      "mi set wide",
      "mi register imputed y",
      "mi set M = 2",
      "replace _1_y = 210 in 2",
      "replace _2_y = 220 in 2",
      'save "ipats.dta", replace',
      "drop _all",
      "input nurseid exp",
      "10 5",
      "20 12",
      "end",
      'save "nurses.dta", replace',
      'use "ipats.dta", clear',
      'mi merge m:1 nurseid using "nurses.dta", keep(match) gen(hm)',
      'display "MR_N=" r(N_result)',
      'display "MR_M=" r(M_result)',
      'display "MR_NV=" r(newvars)',
      'save "merged.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "MR_N"), 3)
  expect_equal(manual_num(res, "MR_M"), 2)
  out <- haven::read_dta(file.path(res$workdir, "merged.dta"))
  expect_equal(as.numeric(out$exp[order(out$id)]), c(5, 12, 5))
  expect_equal(as.numeric(out$`_1_y`[order(out$id)]), c(100, 210, 300), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_y`[order(out$id)]), c(100, 220, 300), tolerance = 1e-6)
})
