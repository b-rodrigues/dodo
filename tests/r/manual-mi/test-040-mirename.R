# Stata 19 Multiple-Imputation Reference Manual — mi rename
# https://www.stata.com/manuals/mimirename.pdf

test_that("mi rename renames imputed, passive, and regular variables across all styles", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi rename b b_new",
      "mi rename c c_new, noupdate",
      "mi rename a a_new, noupdate",
      "mi describe",
      'display "R_IVARS=" r(ivars)',
      'display "R_PVARS=" r(pvars)',
      'display "R_RVARS=" r(rvars)',
      'save "ren_wide.dta", replace',
      "mi convert flongsep rfs, clear",
      "mi rename b_new b2",
      "mi extract 1, clear",
      'save "ren_fs_m1.dta", replace',
      "mi erase rfs"
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "R_IVARS"), "b_new")
  expect_identical(manual_tag(res, "R_PVARS"), "c_new")
  expect_identical(manual_tag(res, "R_RVARS"), "a_new")

  rw <- haven::read_dta(file.path(res$workdir, "ren_wide.dta"))
  expect_true(all(c("a_new", "b_new", "c_new", "_1_b_new", "_2_b_new", "_1_c_new", "_2_c_new") %in% names(rw)))
  expect_equal(as.numeric(rw$`_2_b_new`), c(2, 5.5), tolerance = 1e-6)

  rfs <- haven::read_dta(file.path(res$workdir, "ren_fs_m1.dta"))
  expect_true("b2" %in% names(rfs))
  expect_equal(as.numeric(rfs$b2), c(2, 4.5), tolerance = 1e-6)
})
