# Stata 19 Multiple-Imputation Reference Manual — mi convert
# https://www.stata.com/manuals/mimiconvert.pdf
#
# Also exercises the four dataset styles from [MI] Styles using miproto.dta:
# https://www.stata.com/manuals/mistyles.pdf

test_that("mi convert round-trips wide, flong, mlong, and flongsep faithfully matching [MI] Styles & mi convert", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      'display "WIDE_INIT"',
      "mi query",
      'display "WIDE_STYLE=" r(style)',
      'display "WIDE_M=" r(M)',
      'display "WIDE_N=" _N',
      "list",
      'save "wide_copy.dta", replace',
      'display "FLONG"',
      "mi convert flong, clear",
      'display "FLONG_STYLE=" r(style)',
      "mi query",
      'display "FLONG_Q_STYLE=" r(style)',
      'display "FLONG_Q_M=" r(M)',
      'display "FLONG_N=" _N',
      'save "flong_copy.dta", replace',
      'display "MLONG"',
      "mi convert mlong, clear",
      "mi query",
      'display "MLONG_Q_STYLE=" r(style)',
      'display "MLONG_Q_M=" r(M)',
      'display "MLONG_N=" _N',
      'save "mlong_copy.dta", replace',
      'display "FLONGSEP"',
      "mi convert flongsep example, clear",
      "mi query",
      'display "FS_Q_STYLE=" r(style)',
      'display "FS_Q_NAME=" r(name)',
      'display "FS_Q_M=" r(M)',
      'display "FS_N=" _N',
      "save example, replace",
      'display "BACK_WIDE"',
      "mi convert wide, clear",
      "mi query",
      'display "BW_STYLE=" r(style)',
      'display "BW_M=" r(M)',
      'display "BW_N=" _N',
      'save "wide_roundtrip.dta", replace',
      "mi erase example"
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_identical(manual_tag(res, "WIDE_STYLE"), "wide")
  expect_equal(manual_num(res, "WIDE_M"), 2)
  expect_equal(manual_num(res, "WIDE_N"), 2)

  expect_identical(manual_tag(res, "FLONG_Q_STYLE"), "flong")
  expect_equal(manual_num(res, "FLONG_Q_M"), 2)
  expect_equal(manual_num(res, "FLONG_N"), 6)

  expect_identical(manual_tag(res, "MLONG_Q_STYLE"), "mlong")
  expect_equal(manual_num(res, "MLONG_Q_M"), 2)
  expect_equal(manual_num(res, "MLONG_N"), 4)

  expect_identical(manual_tag(res, "FS_Q_STYLE"), "flongsep")
  expect_identical(manual_tag(res, "FS_Q_NAME"), "example")
  expect_equal(manual_num(res, "FS_Q_M"), 2)
  expect_equal(manual_num(res, "FS_N"), 2)

  expect_identical(manual_tag(res, "BW_STYLE"), "wide")
  expect_equal(manual_num(res, "BW_M"), 2)
  expect_equal(manual_num(res, "BW_N"), 2)

  # R oracle verification on saved .dta files via haven::read_dta()
  w0 <- haven::read_dta(file.path(res$workdir, "wide_copy.dta"))
  fl <- haven::read_dta(file.path(res$workdir, "flong_copy.dta"))
  ml <- haven::read_dta(file.path(res$workdir, "mlong_copy.dta"))
  wrt <- haven::read_dta(file.path(res$workdir, "wide_roundtrip.dta"))

  expect_equal(nrow(w0), 2L)
  expect_equal(as.numeric(w0$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(w0$`_2_b`), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(w0$`_1_c`), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(w0$`_2_c`), c(3, 9.5), tolerance = 1e-6)

  # flong: 6 rows (m=0: 2 rows, m=1: 2 rows, m=2: 2 rows)
  expect_equal(nrow(fl), 6L)
  fl_m1 <- fl[fl$`_mi_m` == 1, ]
  fl_m2 <- fl[fl$`_mi_m` == 2, ]
  expect_equal(as.numeric(fl_m1$b), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(fl_m2$b), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(fl_m1$c), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(fl_m2$c), c(3, 9.5), tolerance = 1e-6)
  expect_true(all(is.na(fl$`_mi_miss`[fl$`_mi_m` > 0])))

  # mlong: 4 rows (m=0: 2 rows, m=1: 1 incomplete row, m=2: 1 incomplete row)
  expect_equal(nrow(ml), 4L)
  expect_equal(as.numeric(ml$b[ml$`_mi_m` == 1]), 4.5, tolerance = 1e-6)
  expect_equal(as.numeric(ml$b[ml$`_mi_m` == 2]), 5.5, tolerance = 1e-6)

  # Round-trip back to wide matches original
  expect_equal(as.numeric(wrt$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(wrt$`_2_b`), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(wrt$`_1_c`), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(wrt$`_2_c`), c(3, 9.5), tolerance = 1e-6)

  # flongsep files were erased by `mi erase example`
  expect_false(file.exists(file.path(res$workdir, "example.dta")))
  expect_false(file.exists(file.path(res$workdir, "_1_example.dta")))
  expect_false(file.exists(file.path(res$workdir, "_2_example.dta")))
})

test_that("Styles manual example: construct miproto from scratch matches Stata 19", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input a b",
      "1 2",
      "4 .",
      "end",
      "mi set wide",
      "mi set M = 2",
      "mi register regular a",
      "mi register imputed b",
      "replace _1_b = 4.5 in 2",
      "replace _2_b = 5.5 in 2",
      "mi passive: generate c = a + b",
      "order a b c _1_b _2_b _1_c _2_c _mi_miss",
      'save "built.dta", replace',
      "mi describe"
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  built <- haven::read_dta(file.path(res$workdir, "built.dta"))
  expect_equal(as.numeric(built$a), c(1, 4))
  expect_equal(as.numeric(built$b), c(2, NA))
  expect_equal(as.numeric(built$c), c(3, NA))
  expect_equal(as.numeric(built$`_1_b`), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(built$`_2_b`), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(built$`_1_c`), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(built$`_2_c`), c(3, 9.5), tolerance = 1e-6)
  expect_equal(as.numeric(built$`_mi_miss`), c(0, 1))
})
