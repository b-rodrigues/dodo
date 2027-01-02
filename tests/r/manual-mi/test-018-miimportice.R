# Stata 19 Multiple-Imputation Reference Manual — mi import ice
# https://www.stata.com/manuals/mimiimportice.pdf

test_that("mi import ice imports icedata.dta with automatic and passive(c)", {
  res <- run_manual_example(
    c(
      'use "icedata.dta", clear',
      "mi import ice, automatic passive(c)",
      "mi describe",
      'display "D_STYLE=" r(style)',
      'display "D_M=" r(M)',
      'display "D_IVARS=" r(ivars)',
      'display "D_PVARS=" r(pvars)',
      "mi varying",
      "mi convert wide, clear",
      'save "ice_wide.dta", replace'
    ),
    data = "icedata"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D_STYLE"), "flong")
  expect_equal(manual_num(res, "D_M"), 2)
  expect_identical(manual_tag(res, "D_IVARS"), "b")
  expect_identical(manual_tag(res, "D_PVARS"), "c")

  out <- haven::read_dta(file.path(res$workdir, "ice_wide.dta"))
  expect_equal(as.numeric(out$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_b`), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_1_c`), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_c`), c(3, 9.5), tolerance = 1e-6)
})
