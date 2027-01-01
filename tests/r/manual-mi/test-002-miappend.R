# Stata 19 Multiple-Imputation Reference Manual — mi append
# https://www.stata.com/manuals/mimiappend.pdf

test_that("mi append appends non-mi and mi datasets across m=0..max(M_master,M_using)", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id x y",
      "1 1 10",
      "2 2 .",
      "end",
      "mi set wide",
      "mi register imputed y",
      "mi set M = 2",
      "replace _1_y = 21 in 2",
      "replace _2_y = 22 in 2",
      'save "west.dta", replace',
      "drop _all",
      "input id x y",
      "3 3 .",
      "4 4 40",
      "end",
      "mi set wide",
      "mi register imputed y",
      "mi set M = 2",
      "replace _1_y = 31 in 1",
      "replace _2_y = 32 in 1",
      'save "east.dta", replace',
      'use "west.dta", clear',
      'mi append using "east.dta", gen(src)',
      'display "NM=" r(N_master)',
      'display "NU=" r(N_using)',
      'display "MM=" r(M_master)',
      'display "MU=" r(M_using)',
      'save "combined.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "NM"), 2)
  expect_equal(manual_num(res, "NU"), 2)
  expect_equal(manual_num(res, "MM"), 2)
  expect_equal(manual_num(res, "MU"), 2)

  out <- haven::read_dta(file.path(res$workdir, "combined.dta"))
  expect_equal(nrow(out), 4L)
  expect_equal(as.numeric(out$src), c(0, 0, 1, 1))
  expect_equal(as.numeric(out$`_1_y`), c(10, 21, 31, 40), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_y`), c(10, 22, 32, 40), tolerance = 1e-6)
})
