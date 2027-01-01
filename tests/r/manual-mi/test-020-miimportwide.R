# Stata 19 Multiple-Imputation Reference Manual — mi import wide
# https://www.stata.com/manuals/mimiimportwide.pdf

test_that("mi import wide imports wi.dta matching Stata 19", {
  res <- run_manual_example(
    c(
      'use "wi.dta", clear',
      "mi import wide, imputed(b=b1 b2 c=c1 c2) drop",
      "mi describe",
      'display "D_STYLE=" r(style)',
      'display "D_M=" r(M)',
      'display "D_IVARS=" r(ivars)',
      "mi varying",
      'save "wi_out.dta", replace',
      "mi convert flong, clear",
      'save "wi_flong.dta", replace'
    ),
    data = "wi"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D_STYLE"), "wide")
  expect_equal(manual_num(res, "D_M"), 2)
  expect_identical(manual_tag(res, "D_IVARS"), "b c")

  w <- haven::read_dta(file.path(res$workdir, "wi_out.dta"))
  expect_true(all(c("a", "b", "c", "_mi_miss", "_1_b", "_2_b", "_1_c", "_2_c") %in% names(w)))
  expect_equal(as.numeric(w$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(w$`_2_c`), c(3, 9.5), tolerance = 1e-6)

  fl <- haven::read_dta(file.path(res$workdir, "wi_flong.dta"))
  expect_equal(nrow(fl), 6L)
})
