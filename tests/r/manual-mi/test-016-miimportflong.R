# Stata 19 Multiple-Imputation Reference Manual — mi import flong
# https://www.stata.com/manuals/mimiimportflong.pdf

test_that("mi import flong imports ourunsetdata.dta matching Stata 19", {
  res <- run_manual_example(
    c(
      'use "ourunsetdata.dta", clear',
      "mi import flong, m(m) id(subject) imputed(b) passive(c)",
      "mi describe",
      'display "D_STYLE=" r(style)',
      'display "D_M=" r(M)',
      'display "D_N=" r(N)',
      'display "D_COMP=" r(N_complete)',
      'display "D_INC=" r(N_incomplete)',
      'display "D_IVARS=" r(ivars)',
      'display "D_PVARS=" r(pvars)',
      "mi varying",
      'display "V_SS=" r(uvars_s_s)',
      "drop m",
      "mi varying",
      'display "V_SS2=[" r(uvars_s_s) "]"',
      "mi convert wide, clear",
      'save "imp_flong_wide.dta", replace'
    ),
    data = "ourunsetdata"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D_STYLE"), "flong")
  expect_equal(manual_num(res, "D_M"), 2)
  expect_equal(manual_num(res, "D_N"), 2)
  expect_equal(manual_num(res, "D_COMP"), 1)
  expect_equal(manual_num(res, "D_INC"), 1)
  expect_identical(manual_tag(res, "D_IVARS"), "b")
  expect_identical(manual_tag(res, "D_PVARS"), "c")
  expect_identical(manual_tag(res, "V_SS"), "m")
  expect_identical(manual_tag(res, "V_SS2"), "[]")

  out <- haven::read_dta(file.path(res$workdir, "imp_flong_wide.dta"))
  expect_equal(as.numeric(out$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_b`), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_1_c`), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_c`), c(3, 9.5), tolerance = 1e-6)
})
