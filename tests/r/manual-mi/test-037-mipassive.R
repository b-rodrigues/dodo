# Stata 19 Multiple-Imputation Reference Manual — mi passive
# https://www.stata.com/manuals/mimipassive.pdf

test_that("mi passive creates and replaces passive variables across wide, mlong, flong, and flongsep", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi passive: gen d = a * b",
      'save "p_wide.dta", replace',
      "mi convert flong, clear",
      "mi passive: replace d = d + 1",
      'save "p_flong.dta", replace',
      "mi convert mlong, clear",
      "mi passive: gen e = b^2",
      'save "p_mlong.dta", replace',
      "mi convert flongsep pfs, clear",
      "mi passive: gen f = b + 10",
      "mi extract 2, clear",
      'save "p_fs_m2.dta", replace',
      "mi erase pfs"
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)

  pw <- haven::read_dta(file.path(res$workdir, "p_wide.dta"))
  expect_equal(as.numeric(pw$`_1_d`), c(2, 18), tolerance = 1e-6)
  expect_equal(as.numeric(pw$`_2_d`), c(2, 22), tolerance = 1e-6)

  pf <- haven::read_dta(file.path(res$workdir, "p_flong.dta"))
  expect_equal(as.numeric(pf$d[pf$`_mi_m` == 1]), c(3, 19), tolerance = 1e-6)
  expect_equal(as.numeric(pf$d[pf$`_mi_m` == 2]), c(3, 23), tolerance = 1e-6)

  pm <- haven::read_dta(file.path(res$workdir, "p_mlong.dta"))
  expect_equal(as.numeric(pm$e[pm$`_mi_m` == 1]), 4.5^2, tolerance = 1e-6)
  expect_equal(as.numeric(pm$e[pm$`_mi_m` == 2]), 5.5^2, tolerance = 1e-6)

  pfs <- haven::read_dta(file.path(res$workdir, "p_fs_m2.dta"))
  expect_equal(as.numeric(pfs$f), c(12, 15.5), tolerance = 1e-6)
})
