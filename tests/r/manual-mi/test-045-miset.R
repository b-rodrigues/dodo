# Stata 19 Multiple-Imputation Reference Manual — mi set
# https://www.stata.com/manuals/mimiset.pdf

test_that("mi set styles, register, unregister, M=/+=/−=, m−=(), and unset work as specified", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input a b c",
      "1 2 3",
      "4 . 6",
      "end",
      "mi set wide",
      "mi register regular a",
      "mi register imputed b",
      "mi set M = 3",
      "replace _1_b = 10 in 2",
      "replace _2_b = 20 in 2",
      "replace _3_b = 30 in 2",
      "mi query",
      'display "M3=" r(M)',
      "mi set M += 2",
      "mi query",
      'display "M5=" r(M)',
      "mi set M -= 1",
      "mi query",
      'display "M4=" r(M)',
      "mi set m -= (2)",
      "mi query",
      'display "M3B=" r(M)',
      'display "B1=" _1_b[2]',
      'display "B2=" _2_b[2]',
      "mi register passive c",
      "mi unregister c",
      "mi describe",
      'display "PVARS=[" r(pvars) "]"',
      "mi unset",
      "mi query",
      'display "UNSET_STYLE=[" r(style) "]"',
      'save "unset_out.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "M3"), 3)
  expect_equal(manual_num(res, "M5"), 5)
  expect_equal(manual_num(res, "M4"), 4)
  expect_equal(manual_num(res, "M3B"), 3)
  # After dropping m=2, old _3_b becomes new _2_b
  expect_equal(manual_num(res, "B1"), 10, tolerance = 1e-6)
  expect_equal(manual_num(res, "B2"), 30, tolerance = 1e-6)
  expect_identical(manual_tag(res, "PVARS"), "[]")
  expect_identical(manual_tag(res, "UNSET_STYLE"), "[]")

  u <- haven::read_dta(file.path(res$workdir, "unset_out.dta"))
  expect_true("mi_miss" %in% names(u))
  expect_true("b_1" %in% names(u))
  expect_true("b_2" %in% names(u))
})

test_that("mi set flongsep creates m=0 dataset and supports M=", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input a b",
      "1 2",
      "4 .",
      "end",
      "mi set flongsep testfs, replace",
      "mi register imputed b",
      "mi set M = 2",
      "mi query",
      'display "FS_STYLE=" r(style)',
      'display "FS_NAME=" r(name)',
      'display "FS_M=" r(M)',
      "mi erase testfs, clear"
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "FS_STYLE"), "flongsep")
  expect_identical(manual_tag(res, "FS_NAME"), "testfs")
  expect_equal(manual_num(res, "FS_M"), 2)
})
