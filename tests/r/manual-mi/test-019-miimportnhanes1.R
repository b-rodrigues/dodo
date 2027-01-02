# Stata 19 Multiple-Imputation Reference Manual — mi import nhanes1
# https://www.stata.com/manuals/mimiimportnhanes1.pdf

test_that("mi import nhanes1 imports nhorig, nh1, nh2 with uppercase option matching Stata 19", {
  res <- run_manual_example(
    c(
      'use "nhorig.dta", clear',
      "mi import nhanes1 mymi, using(nh1 nh2) id(seqn) uppercase",
      "mi describe",
      'display "D_STYLE=" r(style)',
      'display "D_M=" r(M)',
      'display "D_IVARS=" r(ivars)',
      "mi varying",
      "mi convert flong, clear",
      'save "nh_flong.dta", replace',
      "mi erase mymi"
    ),
    data = c("nhorig", "nh1", "nh2")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "D_STYLE"), "flongsep")
  expect_equal(manual_num(res, "D_M"), 2)
  expect_identical(manual_tag(res, "D_IVARS"), "b c")

  out <- haven::read_dta(file.path(res$workdir, "nh_flong.dta"))
  expect_equal(nrow(out), 6L)
  expect_equal(as.numeric(out$b[out$`_mi_m` == 1]), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$c[out$`_mi_m` == 1]), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$b[out$`_mi_m` == 2]), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$c[out$`_mi_m` == 2]), c(3, 9.5), tolerance = 1e-6)
})
