# Stata 19 Multiple-Imputation Reference Manual — mi import flongsep
# https://www.stata.com/manuals/mimiimportflongsep.pdf

test_that("mi import flongsep imports imorig, im1, im2 matching Stata 19", {
  res <- run_manual_example(
    c(
      'use "imorig.dta", clear',
      "mi import flongsep mymi, using(im1 im2) id(subject) imputed(b) passive(c)",
      "mi describe",
      'display "D_STYLE=" r(style)',
      'display "D_M=" r(M)',
      'display "D_IVARS=" r(ivars)',
      'display "D_PVARS=" r(pvars)',
      "mi varying",
      "mi convert wide, clear",
      'save "imp_fs_wide.dta", replace',
      "mi erase mymi"
    ),
    data = c("imorig", "im1", "im2")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D_STYLE"), "flongsep")
  expect_equal(manual_num(res, "D_M"), 2)
  expect_identical(manual_tag(res, "D_IVARS"), "b")
  expect_identical(manual_tag(res, "D_PVARS"), "c")

  out <- haven::read_dta(file.path(res$workdir, "imp_fs_wide.dta"))
  expect_equal(as.numeric(out$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_b`), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_1_c`), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_c`), c(3, 9.5), tolerance = 1e-6)
})
